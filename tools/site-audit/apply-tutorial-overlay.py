"""Overlay the local outputs of a reviewed bilingual tutorial on a Pages artifact."""
import json
from pathlib import Path
import re
import shutil
import sys


def read(path):
    return json.loads(path.read_text())


def require(condition, message):
    if not condition:
        raise SystemExit(message)


def apply(site, overlay):
    manifest = read(overlay / 'overlay.json')
    slug = manifest['page']
    examples = manifest['examples']
    require(examples and all(re.fullmatch(r'[a-z0-9]+(?:-[a-z0-9]+)*', name)
                             for name in [slug, *examples]), 'Invalid tutorial or example ID')
    require(read(site / 'build-metadata.json')['source_commit'] == manifest['baseline'],
            'Overlay was prepared against another site artifact')
    pages = {f'{lang}/{slug}.html' for lang in ('en', 'zh')}
    indices = {'en/search.json', 'zh/search.json', 'assets/handbook/rendered.json',
               'assets/handbook/step-outputs.json'}
    provenance = {'build-metadata.json', 'build-manifest.json', 'source-snapshot.json'}
    example_paths = re.compile(r'assets/handbook/(?:' + '|'.join(map(re.escape, examples))
                               + r')(?:--[a-z0-9-]+\.(?:png|txt)|\.png)')
    files = {path.relative_to(overlay / 'files').as_posix()
             for path in (overlay / 'files').rglob('*') if path.is_file()}
    remove = set(manifest['remove'])
    shared = pages | indices | provenance
    example_changes = (files - shared) | remove
    require(shared <= files and all(example_paths.fullmatch(path) for path in example_changes)
            and not files & remove, 'Patch contains unexpected paths or is missing required outputs')

    for lang in ('en', 'zh'):
        path = f'{lang}/search.json'
        def unrelated(rows):
            return [row for row in rows if row['url'].split('#', 1)[0] != f'{slug}.html']
        require(unrelated(read(site / path)) == unrelated(read(overlay / 'files' / path)),
                f'{lang} search changes extend beyond {slug}')
    for name in ('rendered.json', 'step-outputs.json'):
        path = f'assets/handbook/{name}'
        def unrelated_records(rows):
            return {key: value for key, value in rows.items() if key.split(':', 1)[0] not in examples}
        require(unrelated_records(read(site / path)) == unrelated_records(read(overlay / 'files' / path)),
                f'{name} changes extend beyond the requested examples')

    for name in remove:
        (site / name).unlink()
    for name in files:
        original = site / name
        original.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(overlay / 'files' / name, original)
    print(f'Applied {slug} in both languages and {len(examples)} handbook example(s)')


if __name__ == '__main__':
    apply(*(Path(arg) for arg in sys.argv[1:]))
