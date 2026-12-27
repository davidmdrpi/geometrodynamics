"""Archive gates must survive source evolution and still detect lost evidence."""
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess

import pytest

SPEC = importlib.util.spec_from_file_location(
    'bam_release_verifier', Path(__file__).resolve().parents[1]/'scripts/verify_bam_foundations_release.py')
verifier = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(verifier)


@pytest.fixture
def evidence(tmp_path):
    def write(name, content):
        path = tmp_path/name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(content)
        return dict(path=name, bytes=len(content), sha256=hashlib.sha256(content).hexdigest(),
                    git_blob=hashlib.sha1(b'blob '+str(len(content)).encode()+b'\0'+content).hexdigest())

    run = 'experiments/closure_ledger/runs/20261023_deformable_boundary/'
    state = write(run+'case.npz', b'replay bytes')
    record = write(run+'case.json', json.dumps({'state_sha256': state['sha256']}).encode())
    source = write('geometrodynamics/waves/pair_birth.py', b'original = True\n')
    test = write('tests/test_pair_birth.py', b'assert True\n')
    report = write('docs/report.md', b'Original interpretation\n')
    image = write('docs/images/probe.png', b'figure bytes')
    files = [state, record, source, test, report, image]
    manifest = write(run+'manifest.json', json.dumps({'files': files}).encode())

    def git(*args):
        return subprocess.check_output(['git', '-C', str(tmp_path), *args], stderr=subprocess.PIPE).decode().strip()

    git('init', '-q')
    git('add', '.')
    git('-c', 'user.name=Verifier Test', '-c', 'user.email=verifier@example.invalid',
        'commit', '-qm', 'Original evidence')
    ref = git('rev-parse', 'HEAD')
    source['origin_commit'] = ref
    index = dict(release='test', source_commit=ref, imported_files=files+[manifest],
                 component_manifests=[manifest['path']])
    index_path = tmp_path/verifier.INDEX_PATH
    index_path.parent.mkdir(parents=True, exist_ok=True)
    index_path.write_text(json.dumps(index))
    return tmp_path, ref, index, index_path


def test_current_source_tests_and_reports_can_evolve(evidence):
    root, ref, _, _ = evidence
    for name in ('geometrodynamics/waves/pair_birth.py', 'tests/test_pair_birth.py', 'docs/report.md'):
        (root/name).write_text('later upstream correction\n')
    result = verifier.verify(root)
    assert result['unique_files_checked'] == 4
    assert result['source_files_verified'] == 0
    assert verifier.verify(root, ref=ref)['unique_files_checked'] == 7
    assert verifier.verify(root, source_ref=ref)['source_files_verified'] == 7


@pytest.mark.parametrize('name', ['case.json', 'case.npz', 'manifest.json'])
def test_changed_archive_is_rejected(evidence, name):
    root, _, _, _ = evidence
    (root/'experiments/closure_ledger/runs/20261023_deformable_boundary'/name).write_bytes(b'changed')
    with pytest.raises(ValueError, match='Evidence mismatch'):
        verifier.verify(root)


def test_changed_figure_is_rejected(evidence):
    root, _, _, _ = evidence
    (root/'docs/images/probe.png').write_bytes(b'changed')
    with pytest.raises(ValueError, match='Evidence mismatch'):
        verifier.verify(root)


def test_historical_check_uses_ref_even_with_missing_working_files(evidence):
    root, ref, index, _ = evidence
    for entry in index['imported_files']:
        (root/entry['path']).unlink()
    assert verifier.verify(root, ref=ref, source_ref=ref)['unique_files_checked'] == 7
    with pytest.raises(FileNotFoundError):
        verifier.verify(root)


def test_provenance_checks_git_blob_not_just_local_hashes(evidence):
    root, ref, index, path = evidence
    index['imported_files'][2]['git_blob'] = '0'*40
    path.write_text(json.dumps(index))
    verifier.verify(root)  # Internal consistency is explicitly the default scope.
    with pytest.raises(ValueError, match='Source provenance mismatch'):
        verifier.verify(root, source_ref=ref)


def test_missing_ref_fails_explicitly(evidence):
    root, _, _, _ = evidence
    with pytest.raises(ValueError, match='Git ref unavailable'):
        verifier.verify(root, ref='unavailable-release')


def test_wrong_source_commit_rejected(evidence):
    root, ref, index, path = evidence
    index['source_commit'] = '0'*40
    path.write_text(json.dumps(index))
    with pytest.raises(ValueError, match='Source ref does not resolve'):
        verifier.verify(root, source_ref=ref)


def test_release_ref_accepts_explicit_source_successors_and_keeps_original_audit(evidence):
    root, _, index, path = evidence
    def git(*args):
        return subprocess.check_output(['git','-C',str(root),*args],stderr=subprocess.PIPE).decode().strip()
    def commit():
        git('add','.')
        git('-c','user.name=Verifier Test','-c','user.email=verifier@example.invalid',
            'commit','-qm','Release revision')
        return git('rev-parse','HEAD')
    old_ref = commit()  # Include the original index in its historical tree.
    name='geometrodynamics/waves/pair_birth.py'
    data=b'corrected_upstream = True\n'
    (root/name).write_bytes(data)
    replacement=dict(path=name,bytes=len(data),sha256=hashlib.sha256(data).hexdigest())
    index['capstone']={'source_imports':[replacement],'artifacts':[]}
    path.write_text(json.dumps(index))
    new_ref=commit()
    assert verifier.verify(root,ref=new_ref)['unique_files_checked']==7
    assert verifier.verify(root,ref=old_ref)['unique_files_checked']==7
    (root/name).write_text('later development')
    assert verifier.verify(root,ref=new_ref)['unique_files_checked']==7


@pytest.fixture
def catalog():
    spec=importlib.util.spec_from_file_location(
        'bam_catalog_test',Path(__file__).resolve().parents[1]/'scripts/bam_release_catalog.py')
    catalog=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(catalog)
    return catalog


@pytest.fixture
def headline_evidence(tmp_path, catalog):
    data=b'{"error": 6.851590406142806e-10}'
    path=tmp_path/'data.json';path.write_bytes(data)
    entry=dict(path='data.json',bytes=len(data),sha256=hashlib.sha256(data).hexdigest())
    row=dict(title='Throat',file='data.json',source_commit='a'*40,report='report.md',scope='Finite ports',
             metrics=[dict(label='unitarity',pointer='/error',format='.4g')])
    index={'capstone':{'artifacts':[entry],'headlines':[row],'source_imports':[]}}
    notes=tmp_path/catalog.NOTES_PATH;notes.parent.mkdir(parents=True)
    notes.write_text(catalog.START+'\n'+catalog.table(index,tmp_path)+'\n'+catalog.END)
    return catalog,tmp_path,index,notes


def test_headline_uses_declared_rounding(headline_evidence):
    catalog,root,index,notes=headline_evidence
    assert '**6.852e-10**' in notes.read_text()
    assert catalog.verify_catalog(index,root)['headlines_checked']==1


def test_printed_ceiling_does_not_understate_the_integrated_bound(catalog):
    data = {'bound': 4.340419983161276e-5}
    metric = dict(pointer='/bound', format='.3e', round_up=True)
    assert float(catalog.metric_value(data, metric)) == 4.341e-5


def test_printed_value_drift_is_rejected(headline_evidence):
    catalog,root,index,notes=headline_evidence
    notes.write_text(notes.read_text().replace('6.852e-10','6.86e-10'))
    with pytest.raises(ValueError,match='headline drift'):
        catalog.verify_catalog(index,root)


def test_changed_capstone_archive_is_rejected(headline_evidence):
    catalog,root,index,_=headline_evidence
    (root/'data.json').write_text('{"error": 0}')
    with pytest.raises(ValueError,match='Capstone archive mismatch'):
        catalog.verify_catalog(index,root)


def test_wrong_json_pointer_is_rejected(headline_evidence):
    catalog,root,index,_=headline_evidence
    index['capstone']['headlines'][0]['metrics'][0]['pointer']='/missing'
    with pytest.raises(KeyError):
        catalog.verify_catalog(index,root)


def test_sampled_amplification_uses_all_points(headline_evidence):
    catalog,_,_,_=headline_evidence
    metric=dict(pointer='/rows',item_pointer='/powers',operation='max_samples',format='.3f')
    assert catalog.metric_value({'rows':[{'powers':[1.1,2.1]},{'powers':[2.85,1.2]}]},metric)=='2.850'


def test_sampled_amplification_rejects_nonfinite_samples(headline_evidence):
    catalog,_,_,_=headline_evidence
    metric=dict(pointer='/rows',item_pointer='/powers',operation='max_samples',format='.3f')
    with pytest.raises(ValueError,match='Invalid sampled bound'):
        catalog.metric_value({'rows':[{'powers':[1.1,float('nan'),2.1]}]},metric)


@pytest.fixture
def release_dates(tmp_path):
    spec=importlib.util.spec_from_file_location(
        'release_metadata_test',Path(__file__).resolve().parents[1]/'scripts/prepare_bam_release_metadata.py')
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    path=tmp_path/module.CURRENT_INDEX;path.parent.mkdir(parents=True)
    path.write_text(json.dumps({'release':'1.3.5'}))
    (tmp_path/'CITATION.cff').write_text('cff-version: 1.2.0\nversion: 1.3.5\n')
    (tmp_path/'CHANGELOG.md').write_text('# Changelog\n\n## 1.3.5 — release candidate\n\nResults.\n')
    return module,tmp_path


def test_undated_candidate_cannot_publish(release_dates):
    module,root=release_dates
    with pytest.raises(ValueError,match='actual release date'):
        module.prepare(root)


def test_set_release_date_updates_both_files_and_is_idempotent(release_dates):
    module,root=release_dates
    assert module.prepare(root,'2026-10-29')=='2026-10-29'
    assert module.prepare(root)=='2026-10-29'
    module.prepare(root,'2026-10-30')
    assert (root/'CITATION.cff').read_text().count('date-released:')==1
    assert '## 1.3.5 — 2026-10-30' in (root/'CHANGELOG.md').read_text()


def test_inconsistent_dates_cannot_publish(release_dates):
    module,root=release_dates
    module.prepare(root,'2026-10-29')
    path=root/'CHANGELOG.md';path.write_text(path.read_text().replace('2026-10-29','2026-10-30'))
    with pytest.raises(ValueError,match='dates differ'):
        module.prepare(root)


def test_invalid_date_leaves_metadata_untouched(release_dates):
    module,root=release_dates
    before={p:p.read_bytes() for p in (root/'CITATION.cff',root/'CHANGELOG.md')}
    with pytest.raises(ValueError):module.prepare(root,'2026-02-30')
    assert all(p.read_bytes()==content for p,content in before.items())


def test_extrema_name_every_value(headline_evidence):
    catalog,_,_,_=headline_evidence
    metric=dict(pointers=['/a','/b/0'],operation='max',format='.1f',scale=100)
    assert catalog.metric_value({'a':.25,'b':[.5]},metric)=='50.0'
    assert catalog.metric_value({'a':.25,'b':[.5]},{**metric,'operation':'min'})=='25.0'
    assert catalog.metric_value({'a':-.75,'b':[.5]},{**metric,'operation':'max_abs'})=='75.0'
    with pytest.raises(ValueError,match='Invalid extremum'):
        catalog.metric_value({'a':float('nan'),'b':[.5]},metric)


def test_refresh_pins_committed_files_only(evidence):
    root,ref,_,_=evidence
    spec=importlib.util.spec_from_file_location(
        'bam_refresh_test',Path(__file__).resolve().parents[1]/'scripts/bam_release_catalog.py')
    catalog=importlib.util.module_from_spec(spec);spec.loader.exec_module(catalog)
    folder='experiments/closure_ledger/runs/20261023_deformable_boundary'
    index={'capstone':dict(headlines=[dict(file=folder+'/case.json',report='docs/report.md')],
                           archive_directories=[folder])}
    catalog.refresh(index,root)
    assert index['source_commit']==ref==index['capstone']['headlines'][0]['source_commit']
    assert [Path(a['path']).name for a in index['capstone']['artifacts']]==['case.json','case.npz','manifest.json']
    (root/folder/'case.json').write_text('{}')
    with pytest.raises(ValueError,match='differs from HEAD'):
        catalog.refresh(index,root)


def test_every_release_is_checked_and_the_current_one_matches_the_package():
    root=Path(__file__).resolve().parents[1]
    known=verifier.indexes(root)
    assert list(known)==['1.3.5','1.4.39']
    for path in known.values():
        verifier.verify(root,index_path=path)
    import geometrodynamics
    version=geometrodynamics.__version__
    assert known[version]==list(known.values())[-1]
    assert f'version = "{version}"' in (root/'pyproject.toml').read_text()
    assert f'version: {version}\n' in (root/'CITATION.cff').read_text()
    assert f"tags: ['v{version}']" in (root/'.github/workflows/bam-release-assets.yml').read_text()


def test_ref_and_source_ref_check_catalog_even_without_imports(evidence, catalog):
    root, source, original, path = evidence

    def git(*args):
        return subprocess.check_output(['git', '-C', str(root), *args]).decode().strip()

    def commit():
        git('add', '.')
        git('-c', 'user.name=Verifier Test', '-c', 'user.email=verifier@example.invalid',
            'commit', '-qm', 'Test release')
        return git('rev-parse', 'HEAD')

    item = original['imported_files'][1]
    entry = dict(item, source_commit=source, source_path=item['path'])
    row = dict(file=item['path'], title='Replay', scope='Fixture', report='docs/report.md',
               source_commit=source, test='tests/test_pair_birth.py', metrics=[])
    index = dict(release='1.4.39', source_commit=source, notes='docs/notes.md',
                 imported_files=[], component_manifests=[], validation=dict(test_files=[row['test']]),
                 capstone=dict(archive_directories=[str(Path(item['path']).parent)],
                               artifacts=[entry], headlines=[row], source_imports=[]))
    path.write_text(json.dumps(index))
    notes = root/index['notes']
    notes.write_text(catalog.START+'\n'+catalog.table(index, root)+'\n'+catalog.END)
    release = commit()
    notes.write_text('Altered headline')
    bad_notes = commit()
    (root/item['path']).unlink()
    result = verifier.verify(root, ref=release, source_ref=source)
    assert result['capstone_source_files_verified'] == result['unique_files_checked'] == 1
    assert result['headlines_checked'] == 1
    with pytest.raises(ValueError, match='headline drift'):
        verifier.verify(root, ref=bad_notes)
    entry['git_blob'] = '0'*40
    path.write_text(json.dumps(index))
    with pytest.raises(ValueError, match='Historical catalog differs'):
        verifier.verify(root, ref=release)
    git('restore', '--source', release, '--', item['path'], index['notes'])
    with pytest.raises(ValueError, match='provenance mismatch'):
        verifier.verify(root, ref=commit(), source_ref=source)


def test_current_headlines_require_both_a_pin_and_a_test(catalog):
    root = Path(__file__).resolve().parents[1]
    index = json.loads((root/catalog.CURRENT_INDEX).read_text())
    row = index['capstone']['headlines'][0]
    index['validation']['test_files'].remove(row['test'])
    with pytest.raises(ValueError, match='Missing headline test'):
        catalog.verify_catalog(index)
    row['file'] = 'different.json'
    with pytest.raises(ValueError, match='Unpinned headline'):
        catalog.verify_catalog(index)
