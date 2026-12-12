# Solar capture and direct detection limits for a finite-mass scattering mediator

Data for "Solar Capture versus Direct Detection with a Light Mediator", G. Tomar, arXiv:2612.xxxx.

The paper extends arXiv:2203.04210 to a light scattering mediator. It combines the LZ and PICO-60 direct detection constraints with the IceCube 2025 data on solar dark matter annihilation (channels $\tau^+\tau^-$, $W^+W^-$ and $b\bar b$). One NREFT operator is switched on at a time, with independent proton and neutron couplings.

## Files

| File | Content |
|---|---|
| `data/cmax_o{op}.npz` | Upper limits $c^{\max}$ for NREFT operator `op` (1, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15) |
| `data/matrices_lz.npz`, `data/matrices_pico.npz`, `data/matrices_sun.npz` | Response matrices of LZ, PICO-60 and the Sun |
| `data/icecube25_annihilation_rate_{tautau,ww,bb}.txt` | IceCube 2025 limits on $`\Gamma_{\rm ann}`$ for $\tau^+\tau^-$, $W^+W^-$ and $b\bar b$, calculated from the published 90% CL limit on the spin-dependent dark matter-proton cross section, with $`\Gamma_{\rm ann}=C_\odot/2`$ |
| `cmax_checker.py` | `cmax(op, coupling, exp, mchi, mphi, channel)` returns $c^{\max}$ for any $`m_\chi`$ and $`m_\phi`$ |

The three `icecube25_annihilation_rate_*.txt` files have the columns $`m_\chi`$ (GeV) and $`\Gamma_{\rm ann}^{\rm lim}`$ ($\mathrm{s}^{-1}$). The `nan` entries of the $W^+W^-$ table mark masses below about 100 GeV, where the limit is not available.

## Limits: `data/cmax_o{op}.npz`

The limits switch on one operator at a time, including the proton-neutron interference within that operator, following the method of arXiv:2203.04210. The matrices (see below) contain the terms between different operators.

Arrays are named `<coupling>_<experiment>` for `lz` and `pico`, and `<coupling>_<experiment>_<channel>` for `ice` and `comb`.

- `coupling`: `isoscalar` ($c^p = c^n$), `proton`, `neutron`.
- `experiment`: `lz` (LZ), `pico` (PICO-60), `ice` (IceCube), `comb` (combined LZ + PICO-60 + IceCube).
- `channel`: IceCube annihilation channel, `tautau` ($\tau^+\tau^-$), `ww` ($W^+W^-$) or `bb` ($b\bar b$). LZ and PICO-60 do not depend on it.

Grids:

- `mphi` (GeV), 16 values: index 0 is the contact interaction (infinite mass), then $10^{-4}$ to $1$ GeV.
- `mchi_dd` (GeV), 21 values from 3 GeV: used by `lz` and `pico`.
- `mchi` (GeV), 13 values from 20 GeV to 10 TeV: used by `ice` and `comb`.
- Direct detection arrays have shape (21, 16) and solar arrays have shape (13, 16): the first index is $`m_\chi`$ and the second is $`m_\phi`$.
- The 13 values of `mchi` are a subset of the 21 values of `mchi_dd`.
- `nan` entries mark masses below the threshold of an experiment, where it has no sensitivity. For `ww`, the IceCube table starts at about 100 GeV, so `ice` and `comb` are `nan` below it.

$c^{\max}$ is the 90% CL upper limit on $|c|$ in units of $\mathrm{GeV}^{-2}$. The propagator weight $`m_\phi^4/(q^2+m_\phi^2)^2`$ is included. The tables and figures of the paper show $`c^{\max}\, m_W^2`$ (dimensionless) with $`m_W = 80.4`$ GeV.

## Matrices

`matrices_lz.npz`, `matrices_pico.npz` and `matrices_sun.npz` contain the matrices $`\mathbb{N}_{\mathcal{E}}`$ computed with [WimPyDD](https://wimpydd.hepforge.org) (direct detection, arXiv:2106.06207) and [WimPyC](https://wimpydd.hepforge.org) (solar capture, arXiv:2510.21185, included in WimPyDD from version 2.0.0), for dark matter of spin 1/2, including the weight $`m_\phi^4/(q^2+m_\phi^2)^2`$.

- `matrix`: shape (n_bins, n_mchi, n_mphi, 28, 28) for LZ (1 bin) and PICO-60 (2 bins), and (n_mchi, n_mphi, 28, 28) for the Sun.
- `mchi`, `mphi`: the grids (the same as in the limit files).

The 28 indices are the isospin-basis couplings $(c^0, c^1)$ of the operators OPS = [1, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15], in this order, with $c^p = (c^0 + c^1)/2$ and $c^n = (c^0 - c^1)/2$. Let $\boldsymbol{c}$ be the vector of these 28 isospin-basis couplings. For experiment $\mathcal{E}$ (LZ, PICO-60 or the Sun), the number of signal events (the capture rate for the Sun) is

```math
N^{\rm sig}_{\mathcal{E}}(\boldsymbol{c}) = \boldsymbol{c}^{T}\,\mathbb{N}_{\mathcal{E}}\,\boldsymbol{c},
```

where $`\mathbb{N}_{\mathcal{E}}`$ is the matrix stored in `matrix`. In the paper, this quadratic form is given in the section on the rates as quadratic forms, where $\boldsymbol{c}$ is written in the proton-neutron basis; the matrices here are in the isospin basis.

$`\mathbb{N}_{\mathcal{E}}`$ is the full $28\times28$ matrix, so it includes the interference terms between different operators.

The matrices are computed for couplings in units of $\mathrm{GeV}^{-2}$, so $`N^{\rm sig}_{\mathcal{E}}`$ is the number of events (the capture rate for the Sun, in $\mathrm{s}^{-1}$) for couplings given in $\mathrm{GeV}^{-2}$. The $\chi^2$ coefficients of each experiment and the IceCube limits $`\Gamma_{\rm ann}^{\rm lim}(m_\chi)`$ for the three channels are given in the section on the experimental $\chi^2$ and in the appendix on the experimental inputs of the paper.

## Usage

```python
from cmax_checker import cmax
cmax(1, 'proton', 'comb', 100., 1e-3)                 # O1, proton coupling, combined limit, mchi = 100 GeV, mphi = 1 MeV (tau tau channel by default)
cmax(4, 'isoscalar', 'lz', 50.)                       # O4, isoscalar, LZ, contact interaction
cmax(1, 'proton', 'comb', 500., 1e-3, channel='ww')   # O1, proton coupling, combined limit, W+W- channel
cmax(1, 'proton', 'ice', 500., 1e-3, channel='bb')    # O1, proton coupling, IceCube alone, b bbar channel
```

Interpolation is in $`\log_{10} m_\chi`$, $`\log_{10} m_\phi`$ and $`\log_{10} c^{\max}`$. The function returns `nan` outside the computed grid and where an experiment has no sensitivity (dark matter mass below its threshold). It needs `numpy` and `scipy`. Run it from the repository root, or use the `path=` argument to point to the folder with the `cmax_o{op}.npz` files.

## Citation

If you use these results, please cite arXiv:2612.xxxx.

Contact: tomarphysics@gmail.com
