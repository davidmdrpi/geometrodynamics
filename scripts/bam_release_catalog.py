"""Data-bound release headlines and snapshot provenance (standard library)."""
from decimal import Decimal, ROUND_CEILING, localcontext
import hashlib
import json
import math
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
INDEX_PATH = 'docs/releases/bam-foundations-evidence.json'
NOTES_PATH = 'docs/releases/bam-foundations-1.3.5.md'
CURRENT_INDEX = 'docs/releases/bam-1.4.39-evidence.json'
START, END = '<!-- BEGIN VERIFIED RESULTS -->', '<!-- END VERIFIED RESULTS -->'


def pointer(value, path):
    for part in path.strip('/').split('/'):
        key = part.replace('~1', '/').replace('~0', '~')
        value = value[int(key)] if isinstance(value, list) else value[key]
    return value


def metric_value(data, metric):
    if 'pointers' in metric:
        values = [float(pointer(data, path)) for path in metric['pointers']]
        if not values or not all(math.isfinite(x) for x in values):
            raise ValueError('Invalid extremum')
        if metric['operation'] == 'max_abs':
            value = max(map(abs, values))
        else:
            value = {'min': min, 'max': max}[metric['operation']](values)
    else:
        value = pointer(data, metric['pointer'])
    if metric.get('operation') == 'max_samples':
        samples = [float(x) for item in value for x in pointer(item, metric['item_pointer'])]
        if not samples or not all(math.isfinite(x) for x in samples):
            raise ValueError('Invalid sampled bound')
        value = max(samples)
    if metric.get('operation') == 'difference':
        if len(value) != 2:
            raise ValueError('Separation requires exactly two centres')
        value = value[1]-value[0]
    if metric.get('operation') == 'ratio':
        value = float(value) / float(pointer(data, metric['denominator_pointer']))
    if metric['format'] == 's':
        return str(value).lower()
    value = float(value) * metric.get('scale', 1)
    if not math.isfinite(value):
        raise ValueError('Nonfinite release metric')
    if metric['format'] == 'd':
        if not value.is_integer():
            raise ValueError('Nonintegral count')
        return str(int(value))
    if metric.get('round_up'):
        # Do not print an upper bound below the archived value.
        with localcontext() as context:
            context.rounding = ROUND_CEILING
            return format(Decimal.from_float(value), metric['format'])
    return format(value, metric['format'])


def table(index, root=ROOT, *, read=None):
    if read is None:
        def read(name):
            return (root/name).read_bytes()
    lines = ['| Result | Verified measurement | Scope |', '| --- | --- | --- |']
    for row in index['capstone']['headlines']:
        data = json.loads(read(row['file']))
        values = '; '.join(m['label']+': **'+metric_value(data,m)+'**' for m in row['metrics'])
        url = 'https://github.com/davidmdrpi/geometrodynamics/blob/'+row['source_commit']+'/'+row['report']
        lines.append(f"| [{row['title']}]({url}) | {values} | {row['scope']} |")
    return '\n'.join(lines)


def verify_catalog(index, root=ROOT, provenance=False, *, read=None):
    if 'capstone' not in index:
        return {}
    root = Path(root)
    if read is None:
        def read(name):
            return (root/name).read_bytes()
    catalog = index['capstone']
    pinned = {entry['path'] for entry in catalog['artifacts']}
    if 'archive_directories' in catalog:
        if len(pinned) != len(catalog['artifacts']):
            raise ValueError('Duplicate archive path')
        for row in catalog['headlines']:
            if row['file'] not in pinned:
                raise ValueError('Unpinned headline data: '+row['file'])
            if row['test'] not in index['validation']['test_files']:
                raise ValueError('Missing headline test: '+row['test'])
    for entry in catalog['artifacts']:
        data = read(entry['path'])
        if len(data) != entry['bytes'] or hashlib.sha256(data).hexdigest() != entry['sha256']:
            raise ValueError('Capstone archive mismatch: '+entry['path'])
    source_checks = 0
    if provenance:
        for entry in catalog['artifacts']+catalog['source_imports']:
            data = subprocess.check_output(['git', '-C', str(root), 'show',
                                            entry['source_commit']+':'+entry['source_path']])
            blob = hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()
            if (blob != entry['git_blob'] or len(data) != entry['bytes']
                    or hashlib.sha256(data).hexdigest() != entry['sha256']):
                raise ValueError('Capstone provenance mismatch: '+entry['path'])
            source_checks += 1
    rendered = table(index, root, read=read)
    notes = read(index.get('notes', NOTES_PATH)).decode('utf-8')
    expected = START+'\n'+rendered+'\n'+END
    if notes.count(START) != 1 or notes.count(END) != 1 or expected not in notes:
        raise ValueError('Release headline drift; regenerate the notes table')
    return dict(capstone_archives=len(catalog['artifacts']),
                headlines_checked=len(catalog['headlines']), capstone_source_files_verified=source_checks)


def refresh(index, root=ROOT):
    """Pin the index to committed files: hashes, blobs and last commits. Needs Git history."""
    def git(*args):
        return subprocess.check_output(['git', '-C', str(root), *args])

    def last_commit(path):
        commit = git('log', '-1', '--format=%H', 'HEAD', '--', path).decode().strip()
        if not commit:
            raise ValueError('Not committed: '+path)
        return commit

    if git('rev-parse', '--is-shallow-repository').strip() != b'false':
        raise ValueError('Shallow clone: run git fetch --unshallow before pinning commits')
    catalog = index['capstone']
    index['source_commit'] = git('rev-parse', 'HEAD').decode().strip()
    paths = {row['file'] for row in catalog['headlines']}
    for folder in catalog['archive_directories']:
        found = git('ls-files', '-z', '--', folder).decode().split('\0')[:-1]
        if not found:
            raise ValueError('Empty archive: '+folder)
        paths.update(found)
    catalog['artifacts'] = []
    for path in sorted(paths):
        data = git('show', 'HEAD:'+path)
        if (Path(root)/path).read_bytes() != data:
            raise ValueError('Archive differs from HEAD: '+path)
        catalog['artifacts'].append(dict(
            path=path, source_path=path, source_commit=last_commit(path), bytes=len(data),
            sha256=hashlib.sha256(data).hexdigest(),
            git_blob=hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()))
    # Reports carry later review corrections, so link their newest committed text.
    for row in catalog['headlines']:
        row['source_commit'] = last_commit(row['report'])
    return index


if __name__ == '__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--write',action='store_true',help='Regenerate only the delimited notes table')
    p.add_argument('--index',default=CURRENT_INDEX,help='Evidence index, relative to the repository')
    p.add_argument('--refresh',action='store_true',
                   help='First pin the index to the files committed at HEAD (not for published releases)')
    args=p.parse_args()
    index=json.loads((ROOT/args.index).read_text())
    if args.refresh:
        if 'archive_directories' not in index['capstone']:
            p.error('This index is a published snapshot and cannot be refreshed')
        refresh(index)
        (ROOT/args.index).write_text(json.dumps(index,indent=1,ensure_ascii=False)+'\n')
    if args.write:
        path=ROOT/index.get('notes',NOTES_PATH)
        notes=path.read_text()
        before,rest=notes.split(START)
        _,after=rest.split(END)
        path.write_text(before+START+'\n'+table(index)+'\n'+END+after)
    print(json.dumps(verify_catalog(index),indent=2))
