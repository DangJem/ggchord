"""Count checkout code by language, including local roadmap audit source when present."""
from collections import defaultdict
import csv
from pathlib import Path
import subprocess
import sys

if len(sys.argv) != 2:
    raise SystemExit('Usage: python3 extra-inventory.py output.tsv')
listed = subprocess.check_output(['git', 'ls-files', '-co', '--exclude-standard', '-z'])
paths = {Path(name) for name in listed.decode().split('\0') if name}
paths.update(Path('design-roadmap').rglob('*.R'))
languages = {'.r': 'R', '.py': 'Python', '.sh': 'shell', '.rmd': 'R Markdown',
             '.rd': 'Rd', '.js': 'JavaScript', '.css': 'CSS', '.html': 'HTML',
             '.yaml': 'YAML', '.yml': 'YAML'}
totals = defaultdict(lambda: [0, 0, 0])
for path in paths:
    if not path.is_file():
        continue
    directory = path.parts[0] if len(path.parts) > 1 else '(root)'
    language = languages.get(path.suffix.lower())
    if directory in {'R', 'data'} or language is None:
        continue
    if directory == 'tools' and len(path.parts) > 2:
        directory = str(Path(*path.parts[:2]))
    if directory == 'docs' and path.parts[1] == 'deps':
        directory = 'docs/deps'
    content = path.read_bytes()
    stats = totals[(directory, language)]
    stats[0] += 1
    stats[1] += len(content.splitlines())
    stats[2] += len(content)
with Path(sys.argv[1]).open('w', newline='') as output:
    writer = csv.writer(output, delimiter='\t', lineterminator='\n')
    writer.writerow(['directory', 'language', 'files', 'physical_lines', 'bytes'])
    for key, stats in sorted(totals.items()):
        writer.writerow([*key, *stats])
