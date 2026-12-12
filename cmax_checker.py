import numpy as np
from scipy.interpolate import RegularGridInterpolator


def cmax(op, coupling, exp, mchi, mphi=None, path='data', channel='tautau'):
    """c_max (GeV^-2) of operator `op`.
    coupling: 'isoscalar' | 'proton' | 'neutron'
    exp:      'lz' | 'pico' (PICO-60) | 'ice' (IceCube) | 'comb' (LZ+PICO-60+IceCube)
    mchi [GeV];  mphi [GeV], None = contact interaction.
    channel:  IceCube annihilation channel, 'tautau' | 'ww' | 'bb' (only for exp = 'ice' and 'comb'; LZ and PICO-60 do not depend on it).
    Interpolation is in log10 of mchi, mphi and c_max; nan outside the computed grid
    (and where an experiment has no sensitivity, or below the lowest mass of the IceCube table of the channel)."""
    d = np.load(f'{path}/cmax_o{op}.npz')
    m = d['mchi_dd'] if exp in ('lz', 'pico') else d['mchi']
    key = f'{coupling}_{exp}' + ('' if exp in ('lz', 'pico') else f'_{channel}')
    a = d[key]                                    # shape (len(m), 16); column 0 = contact
    ok = np.isfinite(a).any(axis=1)               # drop masses without any limit (e.g. WW below the first mass of its table)
    x, a = np.log10(m[ok]), a[ok]
    if mphi is None:
        return 10 ** np.interp(np.log10(mchi), x, np.log10(a[:, 0]), left=np.nan, right=np.nan)
    y = np.log10(d['mphi'][1:])
    f = RegularGridInterpolator((x, y), np.log10(a[:, 1:]), method='cubic', bounds_error=False, fill_value=np.nan)
    return 10 ** f([[np.log10(mchi), np.log10(mphi)]])[0]


if __name__ == '__main__':
    # check against the appendix table of the paper (combined limit, m_chi = 100 GeV, tau tau channel)
    tests = [(3, 'isoscalar', None, 1.4e-3), (3, 'isoscalar', 1e-2, 7.9e-2), (3, 'isoscalar', 1e-3, 7.7e0),
             (12, 'proton', 1e-2, 2.8e-1), (15, 'neutron', 1e-3, 3.6e3)]
    for op, w, mphi, ref in tests:
        v = cmax(op, w, 'comb', 100., mphi) * 80.4**2
        print(op, w, mphi, f'{v:.1e}', f'{ref:.1e}', 'OK' if abs(v / ref - 1) < 0.05 else 'CHECK')
