#!/usr/bin/env python3
"""Verify the installed exact tight-binding IQA energy-partitioning C ABI; stdlib only."""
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
            'setElectronicTemp': (None, [h, h, c.c_double]),
            'setSolvent': (None, [h, h, c.c_char_p, ip, dp, ip, c.c_char_p]),
            'getEnergy': (None, [h, h, dp]),
            'rdkit_getEnergyDecomposition': (c.c_int, [h, h, ip, c.c_int, dp]),
            'rdkit_getEnergyPartitionAPIVersion': (c.c_int, []),
            'rdkit_setKeepEnergyPartition': (None, [h, h, c.c_int]),
            'rdkit_getEnergyPartition': (c.c_int, [h, h, c.c_int, ip, c.c_int, dp, c.c_int, dp, c.c_int, dp]),
        }
        for method in (0, 1, 2):
            signatures[f'loadGFN{method}xTB'] = (None, [h, h, h, c.c_char_p])
        for kind in ('Environment', 'Molecule', 'Calculator', 'Results'):
            signatures['del' + kind] = (None, [c.POINTER(h)])
        for name, (restype, argtypes) in signatures.items():
            fn = getattr(self.lib, 'xtb_' + name)
            fn.restype, fn.argtypes = restype, argtypes
            setattr(self, name, fn)
        assert self.rdkit_getEnergyPartitionAPIVersion() == 1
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

    def run_case(self, case, method, *, solvent=None, keep_epart=True):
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
        self.setElectronicTemp(self.env, calc, 300.0)
        if solvent is not None:
            grid = c.c_int(230)
            temp = c.c_double(298.15)
            state = c.c_int(1)
            self.setSolvent(self.env, calc, solvent.encode(), c.byref(state),
                            c.byref(temp), c.byref(grid), b'alpb')
            assert not self.error(), self.error()
        if keep_epart:
            self.rdkit_setKeepEnergyPartition(self.env, res, 1)
        self.singlepoint(self.env, mol, calc, res)
        assert not self.error(), self.error()
        etot = c.c_double()
        self.getEnergy(self.env, res, c.byref(etot))
        ed_flags = c.c_int(0)
        ed_vals = (c.c_double * 15)()
        assert self.rdkit_getEnergyDecomposition(self.env, res, c.byref(ed_flags), 15, ed_vals) == 1
        flags = c.c_int(0)
        pairs = (c.c_double * (7 * nat * nat))()
        atoms = (c.c_double * (4 * nat))()
        globs = (c.c_double * 2)()
        ok = self.rdkit_getEnergyPartition(
            self.env, res, nat, c.byref(flags),
            7 * nat * nat, pairs, 4 * nat, atoms, 2, globs)
        return res, float(etot.value), int(ed_flags.value), list(ed_vals), ok, int(flags.value), list(pairs), list(atoms), list(globs)


def verify(prefix, library=None):
    api = API(prefix, library)
    records = []
    try:
        # 1. Opt-in disabled by default.
        _, _, _, _, ok_off, _, _, _, _ = api.run_case(CASES[0], 2, keep_epart=False)
        assert ok_off == 0, 'energy partition must be opt-in'

        # 2. Exact conservation & symmetry across GFN0/1/2, gas & ALPB water.
        for method in (0, 1, 2):
            for solvent in (None, 'water'):
                for case in CASES:
                    name, numbers, _, _, _ = case
                    nat = len(numbers)
                    res, etot, ed_flags, ed_vals, ok, flags, pairs, atoms, globs = api.run_case(
                        case, method, solvent=solvent, keep_epart=True)
                    assert ok == 1, f'failed for {name} GFN{method} solv={solvent}'
                    pair_sums = []
                    max_asym = 0.0
                    for s in range(7):
                        base = s * nat * nat
                        mat = pairs[base:base + nat * nat]
                        pair_sums.append(sum(mat))
                        for i in range(nat):
                            for j in range(i + 1, nat):
                                max_asym = max(max_asym, abs(mat[i * nat + j] - mat[j * nat + i]))
                    assert max_asym < 1e-13, f'asymmetry {max_asym} on {name} GFN{method}'
                    atom_sums = [sum(atoms[s * nat:(s + 1) * nat]) for s in range(4)]

                    reconstructed = 0.0
                    for s in range(7):
                        if flags & (1 << s):
                            reconstructed += pair_sums[s]
                    for s in range(4):
                        if flags & (1 << (7 + s)):
                            reconstructed += atom_sums[s]
                    if flags & (1 << 11):
                        reconstructed += globs[0]
                    if flags & (1 << 12):
                        reconstructed += globs[1]

                    err = abs(reconstructed - etot)
                    assert math.isfinite(err) and err < 1e-10, (
                        f'conservation error {err} on {name} GFN{method} solv={solvent}: '
                        f'reconstructed={reconstructed} etot={etot}'
                    )
                    # Check individual component sums against xtb_rdkit_getEnergyDecomposition.
                    assert abs(pair_sums[1] - ed_vals[2]) < 1e-10  # e_rep
                    if method == 2:
                        assert abs(pair_sums[2] - ed_vals[3]) < 1e-10  # e_es
                        assert abs(pair_sums[3] - ed_vals[4]) < 1e-10  # e_aes
                        assert abs(atom_sums[0] - ed_vals[5]) < 1e-10  # e_axc
                        assert abs((pair_sums[4] + atom_sums[1]) - ed_vals[6]) < 1e-10  # e_disp
                    elif method == 1:
                        assert abs(pair_sums[2] - ed_vals[3]) < 1e-10  # e_es
                        assert abs(pair_sums[4] - ed_vals[6]) < 1e-10  # e_disp
                        assert abs(pair_sums[5] - ed_vals[7]) < 1e-10  # e_xb
                    else:
                        assert abs(pair_sums[4] - ed_vals[6]) < 1e-10  # e_disp
                        assert abs(pair_sums[5] - ed_vals[7]) < 1e-10  # e_xb (SRB)
                        if solvent is None:
                            assert abs(pair_sums[2] - ed_vals[3]) < 1e-10
                        else:
                            # GFN0 e_es includes g_solv in upstream xtb; separated cleanly here.
                            solv_sum = pair_sums[6] + atom_sums[2] + atom_sums[3] + globs[1]
                            assert abs((pair_sums[2] + solv_sum) - ed_vals[3]) < 1e-10
                    if solvent is not None:
                        solv_sum = pair_sums[6] + atom_sums[2] + atom_sums[3] + globs[1]
                        if method >= 1:
                            assert abs(solv_sum - ed_vals[8]) < 1e-10
                            assert abs(pair_sums[6] - ed_vals[11]) < 1e-10  # g_born
                            assert abs(atom_sums[2] - ed_vals[12]) < 1e-10  # g_sasa
                            assert abs(atom_sums[3] - ed_vals[13]) < 1e-10  # g_hb
                            assert abs(globs[1] - ed_vals[14]) < 1e-10      # g_shift
                        else:
                            # Upstream xtb 6.7.1 omits g_born in GFN0+ALPB res%g_solv (addBornDeriv
                            # has an empty p16 branch), while bornMat is included in Amat/ees/etot.
                            assert pair_sums[6] < 0.0
                            assert abs((atom_sums[2] + atom_sums[3] + globs[1]) - ed_vals[8]) < 1e-10

                    # Verify copyResults deep copy on first GFN2 water case.
                    if method == 2 and solvent == 'water' and name == 'water':
                        copied = api.own('Results', api.copyResults(res))
                        cf = c.c_int(0)
                        cp = (c.c_double * (7 * nat * nat))()
                        ca = (c.c_double * (4 * nat))()
                        cg = (c.c_double * 2)()
                        assert api.rdkit_getEnergyPartition(
                            api.env, copied, nat, c.byref(cf),
                            7 * nat * nat, cp, 4 * nat, ca, 2, cg) == 1
                        assert int(cf.value) == flags
                        assert max(abs(a - b) for a, b in zip(cp, pairs)) == 0.0

                    records.append({
                        'case': name, 'method': f'GFN{method}-xTB', 'solvent': solvent,
                        'flags': flags, 'conservation_error_ha': err, 'max_asymmetry_ha': max_asym,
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
