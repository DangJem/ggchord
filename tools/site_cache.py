#!/usr/bin/env python3
"""Content-addressed native intermediates; finalized pages are never cached."""
import argparse
import hashlib
import json
import os
import platform
import shutil
import subprocess
from pathlib import Path
from local_paths import cache_dir, use_local_temp

ROOT = Path(__file__).resolve().parents[1]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def key(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def external_readers():
    readers = {}
    for variable, default in (('GGCHORD_PYTHON', 'python3'), ('GGCHORD_SHOW_COORDS', 'show-coords')):
        command = os.environ.get(variable, default)
        executable = shutil.which(command)
        readers[variable] = dict(command=command, path=executable)
    python = readers['GGCHORD_PYTHON']['path']
    if python:
        script = '''
import importlib.metadata, json, sys
versions = {}
for pkg in ("biopython", "numpy"):
    try:
        versions[pkg] = importlib.metadata.version(pkg)
    except importlib.metadata.PackageNotFoundError:
        versions[pkg] = None
print(json.dumps(dict(version=sys.version.split()[0], packages=versions)))
'''
        result = subprocess.run([python, '-c', script], capture_output=True, text=True)
        if result.returncode == 0:
            readers['GGCHORD_PYTHON']['runtime'] = json.loads(result.stdout)
    return readers


def runtime():
    """Fast, deterministic runtime fingerprint based on tool and package versions."""
    script = '''
pkgs <- c("ggplot2", "pkgdown", "rmarkdown", "ragg", "svglite", "systemfonts",
          "dplyr", "tidyr", "rlang", "scales", "grid")
vers <- lapply(pkgs, function(p) if (requireNamespace(p, quietly = TRUE)) as.character(utils::packageVersion(p)) else NULL)
names(vers) <- pkgs
cat(jsonlite::toJSON(list(
  R = R.version.string,
  platform = R.version$platform,
  capabilities = capabilities(Xchk = FALSE),
  packages = vers,
  pandoc = as.character(rmarkdown::pandoc_version())
), auto_unbox = TRUE))
'''
    r = json.loads(subprocess.check_output(['Rscript', '--vanilla', '-e', script], cwd=ROOT, text=True))
    return dict(
        R=r,
        readers=external_readers(),
        os=platform.platform(),
        pandoc=r['pandoc'],
        locale={'en': 'en', 'zh': 'zh_CN'},
        TZ='UTC',
        seed=1014,
        environment={
            k: v for k, v in os.environ.items()
            if k in {'R_LIBS', 'R_LIBS_SITE', 'R_LIBS_USER', 'R_DEFAULT_PACKAGES',
                     'FONTCONFIG_FILE', 'FONTCONFIG_PATH', 'LC_ALL', 'LC_CTYPE', 'LANG', 'PYTHONPATH'}
        },
    )


def inputs(paths):
    return {
        str(p.relative_to(ROOT)): digest(p)
        for p in sorted(set(paths))
        if p.is_file() and '__pycache__' not in p.parts
        and not any(part.startswith('.') for part in p.relative_to(ROOT).parts)
    }


def shell_inputs():
    return inputs(
        [ROOT / p for p in [
            'DESCRIPTION', '_pkgdown.yml', 'tools/render-website.R',
            'tools/website/handbook.py', 'tools/website/registry.py',
            'tools/website-dependencies.R', 'website/navigation.json',
        ]] + list((ROOT / 'pkgdown').rglob('*'))
    )


def pending_dir():
    return cache_dir() / 'pending-website' / key(str(ROOT))


class Cache:
    def __init__(self, out, enabled=True):
        self.out = out
        self.enabled = enabled
        self.root = cache_dir() / 'website'
        self.pending = pending_dir()
        if self.enabled:
            shutil.rmtree(self.pending, ignore_errors=True)
        self.report = []
        self.producer = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip()
        self.dirty = bool(subprocess.check_output(['git', 'status', '--porcelain'], cwd=ROOT, text=True))

    def restore(self, kind, identity, target):
        token = key(identity)
        entry = self.root / kind / token
        reason = 'disabled' if not self.enabled else 'not_found'
        if self.enabled and entry.is_dir() and not entry.is_symlink():
            try:
                receipt = json.loads((entry / 'entry.json').read_text())
                assert receipt['schema'] == 1 and receipt['kind'] == kind and receipt['identity'] == identity and receipt['status'] == 'verified'
                assert not (entry / 'files').is_symlink()
                assert receipt['files'] and all(not Path(n).is_absolute() and '..' not in Path(n).parts for n in receipt['files'])
                actual = {str(p.relative_to(entry / 'files')): digest(p) for p in (entry / 'files').rglob('*') if p.is_file() and not p.is_symlink()}
                assert not any(p.is_symlink() for p in (entry / 'files').rglob('*'))
                assert actual == receipt['files']
                target.mkdir(parents=True, exist_ok=True)
                shutil.copytree(entry / 'files', target, dirs_exist_ok=True)
                self.report.append(dict(kind=kind, key=token, status='hit', producer=receipt['producer'], producer_dirty=receipt.get('dirty', False), language=identity.get('language'), page=identity.get('page', {}).get('slug', identity.get('slug'))))
                self.write()
                return True
            except (AssertionError, KeyError, ValueError, OSError):
                reason = 'invalid_receipt_or_bytes'
        self.report.append(dict(kind=kind, key=token, status='miss', reason=reason, language=identity.get('language'), page=identity.get('page', {}).get('slug', identity.get('slug'))))
        self.write()
        return False

    def stage(self, kind, identity, source):
        if not self.enabled:
            return
        entry = self.pending / kind / key(identity)
        entry.mkdir(parents=True, exist_ok=True)
        assert not any(p.is_symlink() for p in source.rglob('*'))
        shutil.copytree(source, entry / 'files', dirs_exist_ok=True)
        receipt = dict(
            schema=1, kind=kind, identity=identity, status='pending',
            producer=self.producer, dirty=self.dirty,
            files={str(p.relative_to(source)): digest(p) for p in source.rglob('*') if p.is_file()},
        )
        (entry / 'entry.json').write_text(json.dumps(receipt, sort_keys=True) + '\n')

    def write(self):
        (self.out / 'cache-report.json').write_text(json.dumps(self.report, indent=2) + '\n')


def publish():
    # Run the complete current site check before any entry becomes reusable.
    use_local_temp()
    subprocess.run(['python3', 'tools/check-documentation.py'], cwd=ROOT, check=True)
    out = ROOT / '.site'
    snap = json.loads((out / 'source-snapshot.json').read_text())
    assert snap['status'] == 'verified unchanged across rendering and finalization'
    for group in ['render_inputs', 'archive_inputs']:
        assert all(digest(ROOT / n) == v for n, v in snap[group].items()), 'Build inputs moved before cache promotion'
    manifest = json.loads((out / 'build-manifest.json').read_text())
    for name, expected in manifest['source_sha256'].items():
        assert digest(ROOT / name) == expected
    pending = pending_dir()
    for path in pending.glob('*/*'):
        receipt = json.loads((path / 'entry.json').read_text())
        assert receipt['status'] == 'pending'
        assert {str(p.relative_to(path / 'files')): digest(p) for p in (path / 'files').rglob('*') if p.is_file()} == receipt['files']
        receipt['status'] = 'verified'
        (path / 'entry.json').write_text(json.dumps(receipt, sort_keys=True) + '\n')
        target = cache_dir() / 'website' / receipt['kind'] / key(receipt['identity'])
        target.parent.mkdir(parents=True, exist_ok=True)
        if target.exists():
            shutil.rmtree(target)
        os.replace(path, target)
    shutil.rmtree(pending, ignore_errors=True)
    print('Verified current site and promoted native intermediate cache')


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--verify-and-publish', action='store_true')
    a = ap.parse_args()
    if a.verify_and_publish:
        publish()
