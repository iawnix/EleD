"""Native libraries inherited by an isolated venv, with explicit override priority."""
from pathlib import Path

import pytest

from eled import runtime
from eled.errors import XTBNativeNotFoundError


@pytest.fixture
def prefixes(tmp_path, monkeypatch):
    roots = [tmp_path/name for name in ('venv', 'base', 'activated')]
    for root in roots: (root/'lib').mkdir(parents=True)
    monkeypatch.setattr(runtime.sys, 'prefix', str(roots[0]))
    monkeypatch.setattr(runtime.sys, 'base_prefix', str(roots[1]))
    monkeypatch.setenv('CONDA_PREFIX', str(roots[2]))
    monkeypatch.delenv('XTB_PREFIX', raising=False)
    monkeypatch.delenv('XTB_LIBRARY', raising=False)
    monkeypatch.setattr(runtime.ctypes.util, 'find_library', lambda name: None)
    def load(path):
        if not Path(path).is_file(): raise OSError('missing')
        return object()
    monkeypatch.setattr(runtime.ctypes, 'CDLL', load)
    return roots


def test_venv_prefers_own_library_then_base_before_activated_environment(prefixes):
    venv, base, activated = prefixes
    for root in (base, activated): (root/'lib/libxtb.so').touch()
    assert runtime._find_xtb_library() == str(base/'lib/libxtb.so')
    (venv/'lib/libxtb.so').touch()
    assert runtime._find_xtb_library() == str(venv/'lib/libxtb.so')


def test_explicit_library_failure_never_falls_back_to_base(prefixes, monkeypatch):
    venv, base, _ = prefixes; (base/'lib/libxtb.so').touch()
    with pytest.raises(XTBNativeNotFoundError): runtime._find_xtb_library(venv/'missing.so')
    monkeypatch.setenv('XTB_LIBRARY', str(venv/'missing.so'))
    with pytest.raises(XTBNativeNotFoundError): runtime._find_xtb_library()
    assert runtime._find_xtb_library(base/'lib/libxtb.so') == str(base/'lib/libxtb.so')


def test_source_lock_runtime_and_cpp_hashes_stay_in_sync():
    """Ensure tools/xtb-source.json, src/eled/runtime.py, and cpp/rdXTBTools/XTBTools.cpp never drift."""
    import json
    import re

    root = Path(__file__).resolve().parent.parent
    source_lock = json.loads((root / 'tools/xtb-source.json').read_text(encoding='utf-8'))
    cpp_text = (root / 'cpp/rdXTBTools/XTBTools.cpp').read_text(encoding='utf-8')
    cpp_consts = dict(re.findall(r'constexpr const char \*(\w+)\s*=\s*"([0-9a-f]{40,64})";', cpp_text))

    expected = [
        (source_lock['commit'], runtime._UPSTREAM_GFN0_COMMIT, 'upstreamGFN0Commit'),
        (source_lock['gfn0_fix']['file_sha256'], runtime._UPSTREAM_D4_SHA256, 'upstreamD4SHA256'),
        (source_lock['basis_extension']['patch_sha256'], runtime._BASIS_EXPORT_PATCH, 'basisPatchSHA256'),
        (source_lock['diagnostics_extension']['patch_sha256'], runtime._SCF_DIAGNOSTICS_PATCH, 'scfPatchSHA256'),
        (source_lock['esp_extension']['patch_sha256'], runtime._ESP_EXPORT_PATCH, 'espPatchSHA256'),
        (source_lock['properties_extension']['patch_sha256'], runtime._PROPERTIES_EXPORT_PATCH, 'propertiesPatchSHA256'),
        (source_lock['realspace_extension']['patch_sha256'], runtime._REALSPACE_EXPORT_PATCH, 'realSpacePatchSHA256'),
        (
            source_lock['energy_partition_extension']['patch_sha256'],
            runtime._ENERGY_PARTITION_EXPORT_PATCH,
            'energyPartitionPatchSHA256',
        ),
        (source_lock['almo_eda_extension']['patch_sha256'], runtime._ALMO_EDA_EXPORT_PATCH, 'almoPatchSHA256'),
    ]
    for lock_val, py_val, cpp_name in expected:
        assert py_val == lock_val, f'runtime.py mismatch for {cpp_name}'
        assert cpp_consts.get(cpp_name) == lock_val, f'XTBTools.cpp mismatch for {cpp_name}'
