#!/usr/bin/env python3
"""Verify the installed ALMO-EDA density/Fock evaluation C ABI; stdlib only."""
from __future__ import annotations

import argparse
import ctypes as c
import json
import math
from pathlib import Path

CASES = [
    ('water', [8, 1, 1], [
        (0.0, 0.0, 0.0), (0.0, 1.43233673, 1.10866041), (0.0, -1.43233673, 1.10866041),
    ], 0, 0),
    ('bromomethane_water', [6, 35, 1, 1, 1, 8, 1, 1], [
        (0.0, 0.0, 0.0), (0.0, 0.0, 3.65),
        (1.94, 0.0, -0.68), (-0.97, 1.68, -0.68), (-0.97, -1.68, -0.68),
        (0.0, 0.0, 9.20), (0.0, 1.43, 10.31), (0.0, -1.43, 10.31),
    ], 0, 0),
    ('hydroxyl', [8, 1], [(0.0, 0.0, 0.0), (0.0, 0.0, 1.8)], 0, 1),
]


class API:
    def __init__(self, prefix, library=None):
        self.prefix = Path(prefix)
        self.lib = c.CDLL(str(library or self.prefix / 'lib/libxtb.so'))
        self.handles = []
        h, dp, ip = c.c_void_p, c.POINTER(c.c_double), c.POINTER(c.c_int)
        signatures = {
            'newEnvironment': (h, []), 'setVerbosity': (None, [h, c.c_int]),
            'checkEnvironment': (c.c_int, [h]), 'getError': (None, [h, c.c_char_p, ip]),
            'newMolecule': (h, [h, ip, ip, dp, dp, ip, h, h]),
            'newCalculator': (h, []), 'newResults': (h, []), 'copyResults': (h, [h]),
            'singlepoint': (None, [h, h, h, h]),
            'setMaxIter': (None, [h, h, c.c_int]),
            'setAccuracy': (None, [h, h, c.c_double]),
            'setElectronicTemp': (None, [h, h, c.c_double]),
            'setSolvent': (None, [h, h, c.c_char_p, ip, dp, ip, c.c_char_p]),
            'getEnergy': (None, [h, h, dp]),
            'getCharges': (None, [h, h, dp]),
            'getNao': (None, [h, h, ip]),
            'getOrbitalEigenvalues': (None, [h, h, dp]),
            'getOrbitalOccupations': (None, [h, h, dp]),
            'getOrbitalCoefficients': (None, [h, h, dp]),
            'rdkit_setKeepOverlap': (None, [h, h, c.c_bool]),
            'rdkit_getOverlap': (None, [h, h, c.c_int, dp]),
            'rdkit_getALMOAPIVersion': (c.c_int, []),
            'rdkit_setKeepALMO': (None, [h, h, c.c_int]),
            'rdkit_evalDensityFock': (c.c_int, [h, h, c.c_int, dp, dp, dp, dp]),
        }
        for method in (1, 2):
            signatures[f'loadGFN{method}xTB'] = (None, [h, h, h, c.c_char_p])
        for kind in ('Environment', 'Molecule', 'Calculator', 'Results'):
            signatures['del' + kind] = (None, [c.POINTER(h)])
        for name, (restype, argtypes) in signatures.items():
            fn = getattr(self.lib, 'xtb_' + name)
            fn.restype, fn.argtypes = restype, argtypes
            setattr(self, name, fn)
        assert self.rdkit_getALMOAPIVersion() == 1
        self.env = self.own('Environment', self.newEnvironment())
        self.setVerbosity(self.env, 0)

    def own(self, kind, value):
        assert value
        self.handles.append((kind, value))
        return value

    def close(self):
        for kind, value in reversed(self.handles):
            getattr(self, 'del' + kind)(c.byref(c.c_void_p(value)))
        self.handles.clear()

    def error(self):
        if not self.checkEnvironment(self.env):
            return ''
        buf, size = c.create_string_buffer(4096), c.c_int(4096)
        self.getError(self.env, buf, c.byref(size))
        return buf.value.decode()

    def run_case(self, case, method, *, solvent=None, keep_almo=True):
        _, numbers, coords, charge, spin = case
        nat = len(numbers)
        n = c.c_int(nat)
        q = c.c_double(charge)
        u = c.c_int(spin)
        nums = (c.c_int * nat)(*numbers)
        xyz = (c.c_double * (3 * nat))(*(v for p in coords for v in p))
        mol = self.own('Molecule', self.newMolecule(
            self.env, c.byref(n), nums, xyz, c.byref(q), c.byref(u), None, None))
        calc = self.own('Calculator', self.newCalculator())
        res = self.own('Results', self.newResults())
        param = str(self.prefix / f'share/xtb/param_gfn{method}-xtb.txt').encode()
        getattr(self, f'loadGFN{method}xTB')(self.env, mol, calc, param)
        assert not self.error(), self.error()
        self.setMaxIter(self.env, calc, 250)
        self.setAccuracy(self.env, calc, 0.01)
        self.setElectronicTemp(self.env, calc, 0.0)
        if solvent is not None:
            grid = c.c_int(230)
            temp = c.c_double(298.15)
            state = c.c_int(1)
            self.setSolvent(self.env, calc, solvent.encode(), c.byref(state),
                            c.byref(temp), c.byref(grid), b'alpb')
            assert not self.error(), self.error()
        self.rdkit_setKeepOverlap(self.env, res, True)
        if keep_almo:
            self.rdkit_setKeepALMO(self.env, res, 1)
        self.singlepoint(self.env, mol, calc, res)
        assert not self.error(), self.error()
        etot = c.c_double()
        self.getEnergy(self.env, res, c.byref(etot))
        q_scf = (c.c_double * nat)()
        self.getCharges(self.env, res, q_scf)
        nao_c = c.c_int(0)
        self.getNao(self.env, res, c.byref(nao_c))
        nao = int(nao_c.value)
        emo = (c.c_double * nao)()
        focc = (c.c_double * nao)()
        c_flat = (c.c_double * (nao * nao))()
        s_flat = (c.c_double * (nao * nao))()
        self.getOrbitalEigenvalues(self.env, res, emo)
        self.getOrbitalOccupations(self.env, res, focc)
        self.getOrbitalCoefficients(self.env, res, c_flat)
        self.rdkit_getOverlap(self.env, res, nao * nao, s_flat)
        assert not self.error(), self.error()
        return res, nat, nao, float(etot.value), list(q_scf), list(emo), list(focc), list(c_flat), list(s_flat)

    def eval_pf(self, res, nat, nao, p_flat):
        p_buf = (c.c_double * (nao * nao))(*p_flat)
        e_buf = (c.c_double * 9)()
        f_buf = (c.c_double * (nao * nao))()
        q_buf = (c.c_double * nat)()
        ok = self.rdkit_evalDensityFock(self.env, res, nao, p_buf, e_buf, f_buf, q_buf)
        return int(ok), list(e_buf), list(f_buf), list(q_buf)


def build_density(nao, focc, c_flat):
    # Fortran column-major C(mu, mo) -> c_flat[mo * nao + mu].
    p = [0.0] * (nao * nao)
    for mo in range(nao):
        occ = focc[mo]
        if abs(occ) < 1e-16:
            continue
        base = mo * nao
        for i in range(nao):
            ci = occ * c_flat[base + i]
            row = i * nao
            for j in range(nao):
                p[row + j] += ci * c_flat[base + j]
    return p


def roothaan_residual(nao, f_flat, s_flat, c_flat, emo):
    # Check ||F @ C - S @ C @ diag(emo)||_max (both F and S are symmetric).
    max_err = 0.0
    for mo in range(nao):
        base = mo * nao
        ev = emo[mo]
        for i in range(nao):
            row = i * nao
            fc = 0.0
            sc = 0.0
            for j in range(nao):
                cj = c_flat[base + j]
                fc += f_flat[row + j] * cj
                sc += s_flat[row + j] * cj
            max_err = max(max_err, abs(fc - sc * ev))
    return max_err


def verify(prefix, library=None):
    api = API(prefix, library)
    records = []
    try:
        # 1. Opt-in disabled by default.
        res_off, nat0, nao0, _, _, _, focc0, c0, _ = api.run_case(CASES[0], 2, keep_almo=False)
        p0 = build_density(nao0, focc0, c0)
        ok_off, _, _, _ = api.eval_pf(res_off, nat0, nao0, p0)
        assert ok_off == 0, 'ALMO context must be opt-in'

        # 2. Exact SCF fixed point + Fock variational derivative across GFN1/GFN2, gas & ALPB water.
        for method in (1, 2):
            for solvent in (None, 'water'):
                for case in CASES:
                    name = case[0]
                    res, nat, nao, etot, q_scf, emo, focc, c_flat, s_flat = api.run_case(
                        case, method, solvent=solvent, keep_almo=True
                    )
                    p_scf = build_density(nao, focc, c_flat)
                    ok, energies, f_flat, q_eval = api.eval_pf(res, nat, nao, p_scf)
                    assert ok == 1, f'evalDensityFock failed for {name} GFN{method} solv={solvent}'
                    energy_err = abs(energies[8] - etot)
                    charge_err = max(abs(a - b) for a, b in zip(q_eval, q_scf))
                    roothaan_err = roothaan_residual(nao, f_flat, s_flat, c_flat, emo)
                    assert math.isfinite(energy_err) and energy_err < 1e-11, (
                        f'energy mismatch {energy_err} on {name} GFN{method} solv={solvent}'
                    )
                    assert math.isfinite(charge_err) and charge_err < 1e-11, (
                        f'charge mismatch {charge_err} on {name} GFN{method} solv={solvent}'
                    )
                    assert math.isfinite(roothaan_err) and roothaan_err < 1e-7, (
                        f'Roothaan residual {roothaan_err} on {name} GFN{method} solv={solvent}'
                    )

                    fd_err = None
                    if name == 'water':
                        # Verify exact variational derivative: dE_el / dP == F[P] along a symmetric direction.
                        dp = [0.0] * (nao * nao)
                        for i in range(nao):
                            for j in range(i, nao):
                                val = math.sin(1.3 * (i + 1) + 2.1 * (j + 1)) * 0.05
                                dp[i * nao + j] = val
                                dp[j * nao + i] = val
                        eps = 1e-6
                        p_plus = [a + eps * b for a, b in zip(p_scf, dp)]
                        p_minus = [a - eps * b for a, b in zip(p_scf, dp)]
                        ok_p, e_plus, _, _ = api.eval_pf(res, nat, nao, p_plus)
                        ok_m, e_minus, _, _ = api.eval_pf(res, nat, nao, p_minus)
                        assert ok_p == 1 and ok_m == 1
                        fd_deriv = (e_plus[6] - e_minus[6]) / (2.0 * eps)
                        analytic_deriv = sum(f * d for f, d in zip(f_flat, dp))
                        fd_err = abs(fd_deriv - analytic_deriv)
                        assert math.isfinite(fd_err) and fd_err < 1e-7, (
                            f'Fock derivative mismatch {fd_err} on {name} GFN{method} solv={solvent}: '
                            f'fd={fd_deriv} analytic={analytic_deriv}'
                        )

                    # Verify copyResults preserves AlmoContext on GFN2+water.
                    if method == 2 and solvent == 'water' and name == 'water':
                        copied = api.own('Results', api.copyResults(res))
                        ok_c, e_c, f_c, q_c = api.eval_pf(copied, nat, nao, p_scf)
                        assert ok_c == 1
                        assert max(abs(a - b) for a, b in zip(e_c, energies)) == 0.0
                        assert max(abs(a - b) for a, b in zip(f_c, f_flat)) == 0.0
                        assert max(abs(a - b) for a, b in zip(q_c, q_eval)) == 0.0

                    records.append({
                        'case': name,
                        'method': f'GFN{method}-xTB',
                        'solvent': solvent,
                        'energy_error_ha': energy_err,
                        'charge_error': charge_err,
                        'roothaan_residual_ha': roothaan_err,
                        'fock_fd_error_ha': fd_err,
                    })
    finally:
        api.close()
    return {'api_version': 1, 'cases': records}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('prefix', type=Path)
    parser.add_argument('--library', type=Path)
    args = parser.parse_args()
    print(json.dumps(verify(args.prefix, args.library), indent=2))


if __name__ == '__main__':
    main()
