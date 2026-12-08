"""Archive native samples used for matched-cone fits and finite plateau checks."""
import numpy as np

from .cold_transmitted_flux import OUT


def traces(path, cells):
    feed_path = path/f'feed_{cells}_0.005.npz'
    cone_path = path/f'cone_{cells}_0.005_1.npz'
    if feed_path.exists() and cone_path.exists():
        with np.load(feed_path) as feed, np.load(cone_path) as cone:
            sphere = feed['sphere'][:, :2]
            signals = np.column_stack((cone['v_R'], cone['ray'], cone['center']))
    else:
        sphere = np.loadtxt(path/f'late_sphere_{cells}.csv', delimiter=',')
        signals = np.loadtxt(path/f'late_cone_{cells}.csv', delimiter=',')
    return {'sphere': sphere, 'ray': signals[:, [0, 1]], 'center': signals[:, [0, 2]]}


def export(path, cells):
    runs = traces(path, cells)
    signals = np.column_stack((runs['ray'], runs['center'][:, 1]))
    for label, array, header in (('sphere', runs['sphere'], 'v_R,fixed_sphere_derivative'),
                                 ('cone', signals, 'v_R,extraction_ray_partial,center_partial')):
        # Include samples on both sides of all fit and display endpoints.
        late = array[(array[:, 0] >= 799) & (array[:, 0] <= 1382)]
        if late[0, 0] > 800 or late[-1, 0] < 1380:
            raise ValueError('late trace does not cover the display interval')
        np.savetxt(path/f'late_{label}_{cells}.csv', late, fmt='%.17g', delimiter=',', header=header)


def export_fine_transport(path):
    with np.load(path/'cone_3072_0.005_1.npz') as cone:
        columns = ['v_R', 'p', 'dv_dp', 'ray_flux', 'center_flux', 'tau', 'U', 'mass']
        late = (cone['v_R'] >= 799) & (cone['v_R'] <= 1382)
        values = np.column_stack([cone[name][late] for name in columns])
        squares = np.column_stack([cone[name][late]**2 for name in ('ray', 'center')])
    np.savetxt(path/'late_transport_3072.csv', np.column_stack((values, squares)), fmt='%.17g',
               delimiter=',', header=','.join(columns+['ray_partial_squared', 'center_partial_squared']))


if __name__ == '__main__':
    for cells in (768, 1536, 3072):
        export(OUT/'extended', cells)
    export_fine_transport(OUT/'extended')
