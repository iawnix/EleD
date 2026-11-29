"""Locate and verify the extended xTB runtime used for calculations and provenance."""

from __future__ import annotations
import ctypes
import ctypes.util
from functools import lru_cache
import hashlib
import json
import os
from pathlib import Path
import sys

from .errors import XTBNativeNotFoundError, XTBEnvironmentError


# The reviewed D4 repair, independent of a particular compiled binary. A
# matching build record is emitted only after installed-library regression.
_UPSTREAM_GFN0_COMMIT = '33fe381adde775c4992610c0f90d8914b7572bb5'
_UPSTREAM_D4_SHA256 = '5c4022078296e46dfe6a21a36505ec07402bb1eee88448d735c588676dd6e61c'


def _load_verified_build_manifest(path: str) -> tuple[Path, Path, dict] | None:
    """Load ``share/xtb/eled/build.json`` and verify it matches ``path``'s binary SHA256."""
    try:
        library = Path(path).resolve(strict=True)
        prefix = library.parent.parent
        record = prefix / 'share/xtb/eled/build.json'
        data = json.loads(record.read_text())
        if not isinstance(data, dict) or data.get('schema_version') != 1:
            return None
        capabilities = data.get('capabilities')
        source = data.get('source')
        files = data.get('files')
        if not all(isinstance(value, dict) for value in (capabilities, source, files)):
            return None
        if (prefix / 'lib/libxtb.so').resolve(strict=True) != library:
            return None
        if files.get('lib/libxtb.so') != _fingerprint(library):
            return None
        return library, record, data
    except (OSError, ValueError):
        return None


def _native_gfn0_build(path: str) -> dict | None:
    """Recognize a verified local build without initializing GFN0 to probe it.

    An API/program version alone does not identify the D4 fix. Check the build
    capability and the actual selected library's digest. Missing, stale, or
    malformed records simply leave GFN0 unavailable through the native API.
    """
    loaded = _load_verified_build_manifest(path)
    if loaded is None:
        return None
    library, record, data = loaded
    capabilities = data['capabilities']
    source = data['source']
    fix = source.get('gfn0_fix', {})
    upstream = (
        isinstance(fix, dict)
        and fix.get('kind') == 'upstream'
        and fix.get('commit') == source.get('commit') == _UPSTREAM_GFN0_COMMIT
        and fix.get('file_sha256') == _UPSTREAM_D4_SHA256
    )
    if capabilities.get('native_gfn0') is not True or not upstream:
        return None
    return {
        'manifest': str(record),
        'manifest_sha256': _fingerprint(record),
        'library_sha256': _fingerprint(library),
        'patch_sha256': source.get('patch_sha256'),
        'fix_kind': 'upstream',
        'source_commit': source.get('commit'),
    }


_BASIS_EXPORT_PATCH = '3c18bd5e5c418910e9873e915478458026dba6228cbe19eb0da32fde6f106e2c'
_SCF_DIAGNOSTICS_PATCH = 'd8db37846002ebc19ed6808356cbd83304cc1608915e69956c1a7afc174d18fd'
_ESP_EXPORT_PATCH = 'aca69861eaf5e25b5437553c1a7f3c6117091c7abc3e6b3ab900109f50b70cd0'
_PROPERTIES_EXPORT_PATCH = '56ea1fab2c624e37f851ce3d59d11d73d1a9abd6f9553c5464983c36c07ff817'
_REALSPACE_EXPORT_PATCH = '3a83f515c689230b58ff161d93df5e95e9bdf430785e3983f9258f38303e6e11'
_ENERGY_PARTITION_EXPORT_PATCH = '0d672164c5080b1ae82ff1f8add0a9dcbf6d99b1a151972721b8d1fb4e14a930'
_ALMO_EDA_EXPORT_PATCH = '7f2d033b83671a4fccd108271777e8e26ee6634f6adfd9620171142512368e2a'


def _has_extension_abi(
    path: str,
    *,
    capability_key: str,
    extension_key: str,
    api_version: int,
    patch_sha256: str,
) -> bool:
    if _native_gfn0_build(path) is None:
        return False
    loaded = _load_verified_build_manifest(path)
    if loaded is None:
        return False
    _, _, data = loaded
    extension = data['source'].get(extension_key)
    if not isinstance(extension, dict):
        return False
    return (
        data['capabilities'].get(capability_key) == extension.get('api_version') == api_version
        and extension.get('patch_sha256') == patch_sha256
    )


def _native_diagnostics_build(path: str) -> bool:
    return _has_extension_abi(
        path,
        capability_key='scf_diagnostics_api',
        extension_key='diagnostics_extension',
        api_version=1,
        patch_sha256=_SCF_DIAGNOSTICS_PATCH,
    )


def _native_esp_build(path: str) -> bool:
    """Verify ESP source identity and the selected binary, without an engine call."""
    return _has_extension_abi(
        path,
        capability_key='esp_api',
        extension_key='esp_extension',
        api_version=1,
        patch_sha256=_ESP_EXPORT_PATCH,
    )


def _native_properties_build(path: str) -> bool:
    """Verify extended-properties ABI identity for the selected binary."""
    return _has_extension_abi(
        path,
        capability_key='properties_api',
        extension_key='properties_extension',
        api_version=1,
        patch_sha256=_PROPERTIES_EXPORT_PATCH,
    )


def _native_realspace_build(path: str) -> bool:
    """Verify real-space wavefunction ABI v2 identity for the selected binary."""
    return _has_extension_abi(
        path,
        capability_key='realspace_api',
        extension_key='realspace_extension',
        api_version=2,
        patch_sha256=_REALSPACE_EXPORT_PATCH,
    )


def _native_realspace_api_version(path: str) -> int:
    """Return verified real-space wavefunction ABI version (2 or 0)."""
    return 2 if _native_realspace_build(path) else 0


def _native_energy_partition_build(path: str) -> bool:
    """Verify exact tight-binding IQA energy-partitioning ABI v1 for the selected binary."""
    return _has_extension_abi(
        path,
        capability_key='energy_partition_api',
        extension_key='energy_partition_extension',
        api_version=1,
        patch_sha256=_ENERGY_PARTITION_EXPORT_PATCH,
    )


def _native_almo_eda_build(path: str) -> bool:
    """Verify ALMO-EDA density/Fock evaluation ABI v1 for the selected binary."""
    return _has_extension_abi(
        path,
        capability_key='almo_eda_api',
        extension_key='almo_eda_extension',
        api_version=1,
        patch_sha256=_ALMO_EDA_EXPORT_PATCH,
    )


def _extended_libxtb_build(path: str) -> dict | None:
    """Return the reviewed project engine identity when every extension is present."""
    gfn0 = _native_gfn0_build(path)
    basis = _native_basis_build(path)
    diagnostics = _native_diagnostics_build(path)
    if not gfn0 or not basis or not diagnostics:
        return None
    return {
        'source_commit': gfn0['source_commit'],
        'library_sha256': gfn0['library_sha256'],
        'basis_patch_sha256': basis['patch_sha256'],
        'diagnostics_patch_sha256': _SCF_DIAGNOSTICS_PATCH,
    }


def _require_extended_libxtb(path: str) -> dict:
    """Require the single libxtb profile supported by the public calculation API."""
    build = _extended_libxtb_build(path)
    if build is None:
        from .errors import XTBEnvironmentError
        raise XTBEnvironmentError(
            'eled requires the reviewed extended libxtb build with '
            'basis-export and SCC-diagnostics APIs; run tools/install_native.py '
            'or tools/build_patched_xtb.py'
        )
    return build


def _native_basis_build(path: str) -> dict | None:
    """Recognize the reviewed optional basis ABI for the selected binary."""
    loaded = _load_verified_build_manifest(path)
    if loaded is None:
        return None
    library, record, data = loaded
    extension = data['source'].get('basis_extension')
    if (
        not isinstance(extension, dict)
        or data['capabilities'].get('orbital_basis_api') != 1
        or extension.get('api_version') != 1
        or extension.get('patch_sha256') != _BASIS_EXPORT_PATCH
    ):
        return None
    return {
        'api_version': 1,
        'library_sha256': _fingerprint(library),
        'patch_sha256': extension['patch_sha256'],
        'manifest': str(record),
        'manifest_sha256': _fingerprint(record),
        'source_commit': data['source'].get('commit'),
    }


def _find_xtb_library(library=None) -> str:
    candidate = os.fspath(library) if library is not None else os.environ.get('XTB_LIBRARY')
    patterns = ('libxtb.so*', 'libxtb*.dylib', 'libxtb*.dll', 'xtb.dll')
    candidates = []
    if candidate:
        root = Path(candidate)
        if root.is_dir():
            candidates = [str(p) for pattern in patterns for p in sorted(root.glob(pattern))]
        else:
            candidates = [candidate]
    else:
        # venvs can inherit this package from their base runtime. Search that
        # runtime's native dependencies before unrelated activated environments.
        for prefix in (sys.prefix, sys.base_prefix, os.environ.get('CONDA_PREFIX'), os.environ.get('XTB_PREFIX')):
            if prefix:
                for subdir in ('lib', 'Library/bin', 'bin'):
                    for pattern in patterns:
                        candidates.extend(str(p) for p in sorted((Path(prefix) / subdir).glob(pattern)))
        found = ctypes.util.find_library('xtb')
        if found:
            candidates.append(found)
    errors = []
    for path in dict.fromkeys(candidates):
        if path.endswith('.a'):
            continue
        try:
            ctypes.CDLL(path)
        except OSError as exc:
            errors.append(str(exc))
        else:
            return str(Path(path).resolve()) if Path(path).exists() else path
    detail = '; '.join(errors[-2:])
    raise XTBNativeNotFoundError(
        f'could not load shared xTB library {candidate or "libxtb"!r}'
        + (f': {detail}' if detail else '')
    )


@lru_cache(maxsize=64)
def _file_digest(path: str, size: int, mtime_ns: int, ctime_ns: int) -> str:
    digest = hashlib.sha256()
    with open(path, 'rb') as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def _fingerprint(path: Path) -> str:
    stat = path.stat()
    return _file_digest(str(path.resolve()), stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns)


def _engine_identity(backend: str, path: str) -> dict:
    location = Path(path)
    digest = _fingerprint(location) if location.is_file() else None
    version = None
    # The C API exposes an ABI version, not the xTB program version. Record a
    # package version only when this file belongs to an identifiable conda install.
    if backend == 'native' and location.is_file():
        for parent in location.parents:
            records = parent / 'conda-meta'
            if records.is_dir():
                for record in records.glob('xtb-*.json'):
                    data = json.loads(record.read_text())
                    if data.get('name') == 'xtb' and str(location.relative_to(parent)) in data.get('files', []):
                        version = data['version']
                break
    identity = {'backend': backend, 'path': path, 'sha256': digest, 'version': version}
    if backend == 'native':
        identity['native_gfn0'] = _native_gfn0_build(path)
        identity['orbital_basis'] = _native_basis_build(path)
        identity['scf_diagnostics'] = _native_diagnostics_build(path)
        identity['properties_api'] = _native_properties_build(path)
        identity['realspace_api'] = _native_realspace_build(path)
        identity['energy_partition_api'] = _native_energy_partition_build(path)
        identity['almo_eda_api'] = _native_almo_eda_build(path)
        identity['extended'] = _extended_libxtb_build(path)
    return identity


def _parameter_context() -> dict:
    names = ('XTBPATH', 'XTBHOME', 'XTB_PREFIX', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS')
    environment = {name: os.environ.get(name) for name in names}
    roots = [Path.cwd()]
    roots.extend(Path(p) for p in os.environ.get('XTBPATH', '').split(os.pathsep) if p)
    files = {str(p.resolve()): _fingerprint(p) for root in roots for p in root.glob('param_gfn*.txt') if p.is_file()}
    return {'environment': environment, 'parameter_files': files}


def _parameter_file(method: str, engine_path: str) -> dict | None:
    if method == 'GFN-FF':
        return None
    filename = f'param_{method.lower()}.txt'
    roots = [Path(p) for p in os.environ.get('XTBPATH', '').split(os.pathsep) if p]
    location = Path(engine_path)
    roots.extend(parent / 'share' / 'xtb' for parent in location.parents)
    for root in roots:
        path = root / filename
        if path.is_file():
            return {'path': str(path.resolve()), 'sha256': _fingerprint(path)}
    if method == 'GFN0-xTB':
        raise XTBEnvironmentError(f'cannot locate {filename}; set XTBPATH to the xTB parameter directory')
    return None  # GFN1/2 have built-in parameters as well.
