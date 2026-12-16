"""Storage for disposable development output outside the checkout."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
import tempfile


ROOT = Path(__file__).resolve().parents[1]


def outside_sync(path):
    home = Path.home()
    excluded = (ROOT, home / 'Library/CloudStorage', home / 'Library/Mobile Documents')
    return all(path != parent.resolve() and parent.resolve() not in path.parents
               for parent in excluded)


def cache_dir():
    home = Path.home()
    if sys.platform == 'darwin':
        base = home / 'Library/Caches'
    elif sys.platform == 'win32':
        base = Path(os.environ.get('LOCALAPPDATA') or home / 'AppData/Local')
    else:
        base = Path(os.environ.get('XDG_CACHE_HOME') or home / '.cache')
    path = Path(os.environ.get('GGCHORD_CACHE_DIR') or base / 'ggchord').expanduser()
    if not path.is_absolute():
        raise ValueError('GGCHORD_CACHE_DIR must be an absolute path')
    path = path.resolve()
    if not outside_sync(path):
        raise ValueError(f'ggchord cache must be outside the checkout and cloud folders: {path}')
    return path


def use_local_temp():
    cache = cache_dir()
    directory = cache / 'r-tmp'
    if ' ' in str(directory):
        # R's session temporary directory cannot contain spaces.
        candidates = (Path(tempfile.gettempdir()).resolve(), Path('/tmp').resolve())
        directory = next((path for path in candidates if ' ' not in str(path)
                          and path.is_dir() and outside_sync(path)), None)
        if directory is None:
            raise ValueError('Choose a local GGCHORD_CACHE_DIR without spaces for R workers')
    else:
        if directory.is_symlink():
            raise ValueError(f'ggchord temporary directory must be a real directory: {directory}')
        directory.mkdir(mode=0o700, parents=True, exist_ok=True)
    os.environ['GGCHORD_CACHE_DIR'] = str(cache)
    os.environ['GGCHORD_R_TMPDIR'] = str(directory)
    for name in ('TMPDIR', 'TMP', 'TEMP'):
        os.environ[name] = str(directory)
    tempfile.tempdir = str(directory)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command', nargs=argparse.REMAINDER,
                        help='optional command to run with ggchord temporary storage')
    args = parser.parse_args()
    command = args.command
    if command[:1] == ['--']:
        command = command[1:]
    if not command:
        print(cache_dir())
    else:
        use_local_temp()
        return subprocess.call(command)


if __name__ == '__main__':
    sys.exit(main())
