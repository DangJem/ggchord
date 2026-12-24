# Local storage and external cache

Keep scratch outputs, build staging, R temporary files, and one-off audit plots outside the repository checkout (especially when the checkout lives inside OneDrive).

## External cache directory

`tools/local_paths.py` resolves the local cache root outside the repository:

- macOS: `~/Library/Caches/ggchord/`
- Linux: `${XDG_CACHE_HOME:-$HOME/.cache}/ggchord/`
- Windows: `%LOCALAPPDATA%\ggchord\`
- Override: set an absolute `GGCHORD_CACHE_DIR` environment variable.

```sh
# Print the cache directory
python3 tools/local_paths.py

# Run R with TMPDIR pointed to <cache>/r-tmp/
python3 tools/local_paths.py -- Rscript --vanilla <script.R>
```

Website builds stage intermediate artifacts under `<cache>/website/`, diagnostics under `<cache>/website-diagnostics/`, and publish the verified local preview to `.site/`.

## Cleaning ignored local build artifacts

```sh
# Dry run: list ignored local outputs (.site/, *.Rcheck/, legacy temp dirs)
python3 tools/clean-local-artifacts.py

# Remove verified ignored outputs
python3 tools/clean-local-artifacts.py --clean
```
