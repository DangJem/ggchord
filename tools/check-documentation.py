#!/usr/bin/env python3
"""Check bilingual handbook sources and, by default, the local rendered website."""
import argparse
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path
from urllib.parse import unquote, urlsplit
from website.example_text import R_TOKEN, localize_r
from website.handbook import R_FENCE, displayed_source, recipe_steps, step_source
from website.reference_manual import load as load_api_reference, prepare_examples

ROOT = Path(__file__).resolve().parents[1]
WEB = ROOT / 'website'
EXAMPLE = re.compile(r'\{\{example:([a-z0-9-]+)\}\}')
ANCHOR = re.compile(r'\{#([^}]+)\}|\bid="([^"]+)"')
LINK = re.compile(r'\]\(([^)\s]+)\)|\b(?:href|src)="([^"]+)"')
DOUBLE_NUMBERED_H2 = re.compile(r'^##\s+(?:\d+\.|[一二三四五六七八九十]+、)\s*', re.M)
GGPLOT2_ONLY_HELPERS = (
    'scale_fill_manual', 'scale_color_manual', 'scale_colour_manual',
    'scale_fill_gradient', 'scale_fill_gradient2', 'scale_fill_gradientn',
    'scale_fill_viridis_c', 'scale_fill_viridis_d',
    'scale_x_continuous', 'scale_y_continuous', 'scale_x_discrete', 'scale_y_discrete',
    'scale_linetype_manual', 'scale_shape_manual',
    'scale_alpha_continuous', 'scale_size_continuous',
    'facet_wrap', 'facet_grid', 'labs', 'ggtitle', 'xlab', 'ylab',
    'guides', 'guide_legend', 'guide_colorbar', 'guide_colourbar',
    'theme', 'theme_void', 'theme_minimal', 'theme_classic', 'theme_bw',
    'element_text', 'element_line', 'element_rect', 'element_blank',
    'after_stat',
)
GGPLOT2_HELPER_RE = re.compile(r'(?<![A-Za-z0-9_.:])(' + '|'.join(GGPLOT2_ONLY_HELPERS) + r')\s*\(')
EXTERNAL_READERS = (
    ('read_genbank', 'GGCHORD_PYTHON'),
    ('read_chain', 'GGCHORD_PYTHON'),
    ('read_maf', 'GGCHORD_PYTHON'),
    ('read_delta', 'GGCHORD_SHOW_COORDS'),
)


def strip_r_comments_and_strings(source):
    return R_TOKEN.sub(lambda m: ' ' if m['comment'] is not None else ('""' if m[0][:1] in ('"', "'") or m[0][:2] in ('r"', "r'", 'R"', "R'") else m[0]), source)


def read(path):
    return json.loads(path.read_text())


def source_check():
    subprocess.run([sys.executable, 'tools/sync-website-languages.py', '--check'], cwd=ROOT, check=True)
    structure, _ = load_api_reference()
    pages = read(WEB/'pages.json')
    nav = read(WEB/'navigation.json')
    examples = read(WEB/'handbook-examples.json')
    policy = read(WEB/'content-policy.json')
    errors = []

    def require(ok, message):
        if not ok:
            errors.append(message)

    require((policy.get('source_language'), policy.get('generated_language')) == ('en', 'zh'),
            'The handbook requires an English source and reviewed Han translation.')
    by_slug = {page['slug']: page for page in pages}
    require(len(by_slug) == len(pages), 'Duplicate page slugs')
    canonical = [page for page in pages if page['kind'] != 'alias']
    paths = [page['canonical_path'] for page in canonical]
    require(len(paths) == len(set(paths)), 'Duplicate canonical page paths')
    groups = {group['id'] for group in nav}
    require(len(groups) == len(nav), 'Duplicate navigation groups')
    listed = [key for group in nav for key in group['pages']]
    require(set(listed) | {'index'} == {p['slug'] for p in canonical}
            and len(listed) == len(set(listed)), 'Navigation must cover every handbook article exactly once')
    for group in nav:
        require(group['landing'] in group['pages'] and group.get('parent') in {None, *groups},
                'Unknown navigation landing or parent: ' + group['id'])
        for slug in group['pages']:
            require(by_slug.get(slug, {}).get('module') == group['id'],
                    'Incorrect module for navigation entry: ' + slug)
    section_groups = read(WEB/'manual-sections.json')
    for group in nav:
        if group['id'] not in section_groups:
            continue
        sections = [page for section in section_groups[group['id']] for page in section['pages']]
        require((set(sections) | {group['landing']}) == set(group['pages']) and
                len(sections) == len(set(sections)),
                'Manual sections must cover the navigation group: ' + group['id'])
    sources = {row['source'] for row in policy['markdown']}
    active = {p['slug'] for p in canonical}
    require({f'en/{slug}.md' for slug in active} <= sources, 'Missing canonical Markdown translation entry')
    used = set()
    for page in canonical:
        slug = page['slug']
        texts = [(WEB/lang/(slug+'.md')).read_text() for lang in ('en','zh')]
        markers = [EXAMPLE.findall(t) for t in texts]
        require(markers[0] == markers[1], slug+': example identities or order differ by language')
        used.update(markers[0])
        require(ANCHOR.findall(texts[0]) == ANCHOR.findall(texts[1]), slug+': heading anchors differ')
        for lang, text in zip(('en', 'zh'), texts):
            require(bool(page['title'][lang].strip()) and '中文' not in text, lang+'/'+slug+': localized title or language label')
            path = WEB/lang/(slug+'.md')
            # Source links resolve in the checkout before conversion to website paths.
            prose = re.sub(r'^ *```[^\n]*\n.*?^ *``` *$', '', text, flags=re.M|re.S)
            for matches in LINK.findall(prose):
                url = next(v for v in matches if v)
                parts = urlsplit(url)
                if parts.scheme or parts.netloc:
                    continue
                dest = (path.parent/unquote(parts.path)).resolve() if parts.path else path
                require(dest.is_relative_to(ROOT) and dest.exists(), f'{lang}/{slug}: missing source link {url}')
                if parts.fragment and dest.is_file() and dest.suffix == '.md':
                    ids = {a or b for a,b in ANCHOR.findall(dest.read_text())}
                    require(unquote(parts.fragment) in ids, f'{lang}/{slug}: missing source anchor {url}')
    require(used == set(examples), f'Unknown example markers {sorted(used-set(examples))}, unused examples {sorted(set(examples)-used)}')
    files = {p.stem for p in (WEB/'examples').glob('*.R')}
    require(files == set(examples), 'Example scripts and handbook-examples.json differ: '+str(sorted(files ^ set(examples))))
    for name, spec in examples.items():
        require(bool(re.fullmatch(r'[a-z0-9-]+', name)) and spec['kind'] in ('plot','data'), name+': invalid ID or kind')
        require((WEB/'examples'/(name+'.R')).is_file(), name+': missing script')
        if 'fold_code' in spec:
            require(isinstance(spec['fold_code'], bool) and spec['kind']=='plot',
                    name+': only plot example code supports an explicit fold setting')
        if 'figure_only' in spec:
            require(isinstance(spec['figure_only'], bool) and spec['kind']=='plot' and not spec.get('fold_code'),
                    name+': figure-only examples must be plots without an inline code disclosure')
        for step, dimensions in spec.get('step_sizes', {}).items():
            require(spec['kind']=='plot' and step in spec.get('steps', {}) and dimensions and
                    set(dimensions) <= {'width', 'height'} and
                    all(isinstance(value, (int, float)) and value > 0 for value in dimensions.values()),
                    name+': invalid canvas dimensions for checkpoint '+step)
        if spec['kind'] == 'plot':
            require(all(spec.get(dim, 0) > 0 for dim in ('width','height')), name+': missing plot dimensions')
    topics = {p.stem: re.findall(r'\\alias\{([^}]+)\}', p.read_text()) for p in (ROOT/'man').glob('*.Rd')}
    help_topics = {name: topic for topic, names in topics.items() for name in names}
    exports = set(re.findall(r'^export\(([^)]+)\)', (ROOT/'NAMESPACE').read_text(), re.M))
    require(exports <= help_topics.keys(), 'Missing Rd for '+str(sorted(exports-help_topics.keys())))
    flexible = read(WEB/'flexible-parameters.json')
    for api, params in flexible.items():
        require(api in exports and api in help_topics, 'Unknown flexible-parameter function: ' + api)
        if api in help_topics:
            terms = re.findall(r'\\item\{([^}]+)\}', (ROOT/'man'/(help_topics[api]+'.Rd')).read_text())
            documented = {p.strip() for term in terms for p in term.split(',')}
            require(set(params) <= documented, api+': a badge names an undocumented argument')
    require('flex-radius-error' in EXAMPLE.findall((WEB/'en/parameters.md').read_text()) and
            examples.get('flex-radius-error',{}).get('kind') == 'data',
            'The flexible-parameter guide lacks its independently runnable invalid input')
    migrations = read(WEB/'page-migrations.json')
    require(not any('reference/'+name+'.html' in migrations for name in structure['topics']),
            'A current API topic has a retired-page redirect')
    # Validate migration fragments against canonical handbook anchors.
    canonical_by_path = {p['canonical_path']: p['slug'] for p in canonical}
    page_anchors = {
        slug: (
            {a or b for a, b in ANCHOR.findall(text)}
            | {'example-' + ex for ex in EXAMPLE.findall(text)}
        )
        for slug in active
        for text in ((WEB/'en'/(slug+'.md')).read_text(),)
    }
    for path_part, slug in canonical_by_path.items():
        mapping = migrations.get(path_part)
        if not isinstance(mapping, dict):
            continue
        require('' not in mapping,
                f'page-migrations.json: active page {path_part} has a full-page ("") redirect to {mapping.get("")!r}')
        md_text = (WEB/'en'/(slug+'.md')).read_text()
        live_anchors = (
            {a for a in re.findall(r'^#{1,6}\s+.*?\{#([A-Za-z0-9_.:-]+)\}\s*$', md_text, flags=re.M)}
            | {'example-' + ex for ex in EXAMPLE.findall(md_text)}
        )
        colliding = sorted(live_anchors & set(mapping))
        require(not colliding,
                f'page-migrations.json: active page {path_part} redirects live anchor(s) {colliding}')
    for src, mapping in migrations.items():
        if not isinstance(mapping, dict):
            continue
        for old_anchor, dest in mapping.items():
            if not isinstance(dest, str) or '#' not in dest:
                continue
            path_part, frag = dest.split('#', 1)
            if path_part.startswith('reference/') or path_part not in canonical_by_path:
                continue
            slug = canonical_by_path[path_part]
            require(frag in page_anchors[slug],
                    f'page-migrations.json: {src}#{old_anchor} -> missing fragment {path_part}#{frag}')
    # Reject double-numbered ## headings and missing Han R comment translations.
    for slug in active:
        for lang in ('en', 'zh'):
            text = (WEB/lang/(slug+'.md')).read_text()
            prose = re.sub(r'^ *```[^\n]*\n.*?^ *``` *$', '', text, flags=re.M|re.S)
            for m in DOUBLE_NUMBERED_H2.finditer(prose):
                line = prose.splitlines()[prose[:m.start()].count('\n')]
                require(False, f'{lang}/{slug}.md: double-numbered heading ({line.strip()})')
            for fence in R_FENCE.finditer(text):
                try:
                    localize_r(fence[2], 'zh')
                except ValueError as exc:
                    require(False, f'{lang}/{slug}.md fenced R: {exc}')
    # Validate standalone handbook example scripts: Han R comments, ggplot2 imports,
    # and external-parser environment variable lookups.
    for name in examples:
        script_src = displayed_source(name, 'en')
        try:
            localize_r(script_src, 'zh')
        except ValueError as exc:
            require(False, f'example:{name}: {exc}')
        for step_key in recipe_steps(name):
            try:
                localize_r(step_source(name, step_key, 'en'), 'zh')
            except ValueError as exc:
                require(False, f'example:{name}:{step_key}: {exc}')
        code_only = strip_r_comments_and_strings(script_src)
        loads_gg = bool(re.search(r'\blibrary\(\s*["\']?(?:ggplot2|tidyverse)["\']?\s*\)|\brequire\(\s*["\']?ggplot2["\']?\s*\)', code_only))
        if not loads_gg:
            missing_gg = sorted({m.group(1) for m in GGPLOT2_HELPER_RE.finditer(code_only) if m.group(1) not in exports})
            if missing_gg:
                require(False, f'example:{name}: calls bare ggplot2 helper(s) without library(ggplot2): {", ".join(missing_gg)}')
        for fn_name, env_var in EXTERNAL_READERS:
            for call in re.finditer(rf'\b{fn_name}\s*\(([^)]*)\)', code_only):
                if env_var not in script_src:
                    require(False, f'example:{name}: {fn_name}() must honor {env_var} via Sys.getenv()')
                    break
    for topic_name, topic_code in prepare_examples(structure).items():
        try:
            localize_r(topic_code, 'zh')
        except ValueError as exc:
            require(False, f'reference:{topic_name}: {exc}')
    if errors:
        raise SystemExit('\n'.join(dict.fromkeys(errors)))
    print(f'PASS: {len(canonical)} bilingual entries, {len(examples)} example sources, {len(exports)} exports, '
          f'{len(topics)} native help topics and {sum(map(len,flexible.values()))} flexible arguments.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-only', action='store_true')
    parser.add_argument('--reference-only', action='store_true', help='Verify the paired API manual sources')
    parser.add_argument('--lesson-code-snapshot', action='store_true', help='Print registered example fingerprints')
    args = parser.parse_args()
    if args.reference_only:
        structure, _ = load_api_reference()
        print(f'PASS: {len(structure["topics"])} paired API entries')
        return
    if args.lesson_code_snapshot:
        print(json.dumps({name: hashlib.sha256((WEB/'examples'/(name+'.R')).read_bytes()).hexdigest()
                          for name in read(WEB/'handbook-examples.json')}, sort_keys=True))
        return
    source_check()
    if not args.source_only:
        subprocess.run([sys.executable, 'tools/site-audit/check-built.py'], cwd=ROOT, check=True)


if __name__ == '__main__':
    main()
