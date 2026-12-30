"""Render independently authored R examples and their output."""
import hashlib
import html
import json
import re
import struct
from . import ROOT
from .example_text import localize_r

WEB = ROOT / 'website'
EXAMPLE = re.compile(r'\{\{example:([a-z0-9-]+)\}\}')
FIGURE = re.compile(r'\{\{figure:([a-z0-9-]+)\}\}')
PREVIEW = re.compile(r'\{\{preview:([a-z0-9-]+)\}\}')
PREVIEW_GROUP = re.compile(r'(?:\{\{preview:[a-z0-9-]+\}\}\s*)+')
SNIPPET = re.compile(r'\{\{snippet:([a-z0-9-]+):([a-z0-9-]+)\}\}')
STEP = re.compile(r'\{\{step:([a-z0-9-]+):([a-z0-9-]+)\}\}')
SECTION = re.compile(r'^[ \t]*# @section ([a-z0-9-]+)[ \t]*\n', re.M)
CHECKPOINT = re.compile(r'^# @step ([a-z0-9-]+) (data|plot) (.+)\n', re.M)
R_FENCE = re.compile(r'^(```(?:r|\{[^}\n]*\.r\b[^}\n]*\})[ \t]*\n)(.*?)(^```[ \t]*$)', re.M | re.S)
PLASMID_PARTS = WEB / 'examples/plasmid'
PLASMID_SOURCE = re.compile(r'^source\("plasmid/([a-z]+\.R)"\)$', re.M)


def recipe_source(name):
    if name.startswith('plasmid-'):
        path = PLASMID_PARTS / (name.removeprefix('plasmid-') + '.R')
    else:
        path = WEB / 'examples' / (name + '.R')
    source = path.read_text()
    return PLASMID_SOURCE.sub(lambda m: (PLASMID_PARTS/m[1]).read_text().strip() + '\n', source)


def displayed_source(name, lang, section=None):
    source = CHECKPOINT.sub('', recipe_source(name))
    if section:
        sections = SECTION.split(source)[1:]
        matches = [body for key, body in zip(sections[::2], sections[1::2]) if key == section]
        if len(matches) != 1 or not matches[0].strip():
            raise ValueError(f'{name}: expected one nonempty section {section!r}')
        source = matches[0].strip('\n')
    else:
        source = SECTION.sub('', source).strip('\n')
    return localize_r(source, lang)


def execution_plan(name):
    """Evaluate authored R chunks once, inspecting named objects between them."""
    source = recipe_source(name)
    cursor = 0
    steps = {}
    for mark in CHECKPOINT.finditer(source):
        key, kind, expression = mark.groups()
        if key in steps:
            raise ValueError(f'{name}: repeated step {key}')
        chunk = source[cursor:mark.start()]
        # A matching section names the lines to show. A checkpoint on its own
        # after a different section shows only the inspection expression, as the
        # article already displays that case excerpt. Unsectioned short lessons
        # show their full incremental setup before the expression.
        sections = list(SECTION.finditer(chunk))
        if sections:
            shown = chunk[sections[-1].end():].strip() if sections[-1][1] == key else ''
        else:
            shown = chunk.strip()
        steps[key] = dict(key=key, kind=kind, expression=expression,
                          chunk=SECTION.sub('', chunk), shown=shown)
        cursor = mark.end()
    return dict(steps=steps, final=SECTION.sub('', source[cursor:]))


def recipe_steps(name):
    return execution_plan(name)['steps']


def step_source(name, key, lang):
    step = recipe_steps(name)[key]
    return localize_r('\n'.join(filter(None, (step['shown'], step['expression']))), lang)


def manifest():
    return json.loads((WEB / 'handbook-examples.json').read_text())


def step_provenance():
    """Fingerprint the code executed up to each observation, including its printed expression."""
    records = {}
    for name in manifest():
        prior = []
        for key, step in recipe_steps(name).items():
            prior.extend((step['chunk'], step['expression']))
            digest = hashlib.sha256('\n'.join(prior).encode()).hexdigest()
            ext = 'png' if step['kind'] == 'plot' else 'txt'
            records[f'{name}:{key}'] = dict(kind=step['kind'], source_sha256=digest,
                                            file=f'{name}--{key}.{ext}')
    return records


def record_step_outputs(output):
    records = step_provenance()
    for row in records.values():
        row['output_sha256'] = hashlib.sha256((output / row['file']).read_bytes()).hexdigest()
    (output / 'step-outputs.json').write_text(json.dumps(records, indent=2) + '\n')


def image_dimensions(folder, name):
    with (folder / (name + '.png')).open('rb') as image:
        image.seek(16)
        return struct.unpack('>II', image.read(8))


def expand(text, lang, base='../assets', *, output=ROOT / '.site/assets/handbook'):
    from .source_links import site_document
    from .components import flagship_links, manual_home
    text = site_document(text)
    text = R_FENCE.sub(lambda m: m[1] + localize_r(m[2], lang) + m[3], text)
    if '{{manualhome}}' in text:
        text = text.replace('{{manualhome}}', manual_home(lang, base))
    text = re.sub(r'\{\{flagships:([a-z-]+)\}\}', lambda m: flagship_links(m[1], lang), text)
    if '{{case-gallery}}' in text:
        text = text.replace('{{case-gallery}}', case_gallery(lang, base))
    specs = manifest()

    def previews(match):
        figures = []
        for name in PREVIEW.findall(match[0]):
            entry = specs[name]
            caption = html.escape(entry['caption'][lang], quote=True)
            image = f'{base}/handbook/{name}.png'
            target = f'{entry["preview_page"]}.html#example-{name}'
            width, height = image_dimensions(output, name)
            figures.append(f'<figure class="documentation-figure handbook-preview"><a href="{target}">'
                           f'<img src="{image}" alt="{caption}" width="{width}" height="{height}" loading="lazy"></a>'
                           f'<figcaption>{caption}</figcaption></figure>')
        return '<div class="handbook-previews">' + ''.join(figures) + '</div>\n\n'

    text = PREVIEW_GROUP.sub(previews, text)

    def lead_figure(match):
        name = match[1]
        entry = specs[name]
        image = base + '/handbook/' + name + '.png'
        caption = entry.get('caption', {}).get(lang) or entry.get('label', {}).get(lang) or name
        width, height = image_dimensions(output, name)
        size_class = ' wide-output' if entry['width'] >= 10 else ''
        return (f'<figure class="documentation-figure handbook-lead-figure{size_class}">'
                f'<a href="{image}" class="figure-link" data-code-url="#example-{name}">'
                f'<img src="{image}" alt="{html.escape(caption, quote=True)}" width="{width}" height="{height}" loading="eager"></a>'
                f'<figcaption>{html.escape(caption)}</figcaption></figure>\n')

    text = FIGURE.sub(lead_figure, text)
    text = SNIPPET.sub(lambda match: '\n```{.r .case-snippet data-snippet="' +
                       match[1] + ':' + match[2] + '"}\n' +
                       displayed_source(match[1], lang, match[2]) + '\n```\n', text)

    def checkpoint(match):
        name, key = match.groups()
        kind = recipe_steps(name)[key]['kind']
        artifact = f'{name}--{key}'
        step_id = f'{name}:{key}'
        code = (f'\n```{{.r .case-step data-step="{step_id}"}}\n' +
                step_source(name, key, lang) + '\n```\n')
        if specs[name].get('figure_only', False):
            code = ''
        if kind == 'plot':
            css = 'documentation-figure' + (' wide-output' if specs[name].get('figure_only') else '')
            width, height = image_dimensions(output, artifact)
            url = f'{base}/handbook/{artifact}.png'
            label = html.escape(specs[name]['steps'][key][lang], quote=True)
            content = (f'<a href="{url}" class="figure-link"><img src="{url}" alt="{label}" '
                       f'width="{width}" height="{height}" loading="lazy"></a><figcaption>{label}</figcaption>')
        else:
            css = 'data-output'
            label = 'R 控制台输出' if lang == 'zh' else 'R console output'
            console = html.escape((output / (artifact + '.txt')).read_text().rstrip())
            content = f'<figcaption>{label}</figcaption><pre>{console}</pre>'
        return (code + f'\n<figure class="{css} handbook-step-output" data-step="{step_id}" '
                f'data-step-kind="{kind}">{content}</figure>\n')

    text = STEP.sub(checkpoint, text)

    def example(match):
        name = match[1]
        entry = specs[name]
        code = displayed_source(name, lang)
        kind = entry['kind']
        figure_only = entry.get('figure_only', False)
        fence = '\n```{#example-' + name + ' .r .run-example data-example-kind="' + kind + '"}\n' + code + '\n```\n'
        if entry.get('fold_code', False):
            label = '查看 R 示例代码' if lang == 'zh' else 'Show R example code'
            fence = (f'\n<details class="example-code-fold" data-example-fold="{name}">\n'
                     f'<summary>{label}</summary>\n' + fence + '\n</details>\n')
        if kind == 'plot':
            image = base + '/handbook/' + name + '.png'
            caption = entry.get('caption', {}).get(lang) or entry.get('label', {}).get(lang) or name
            width, height = image_dimensions(output, name)
            size_class = ' wide-output' if figure_only or entry['width'] >= 10 else ''
            anchor = f' id="example-{name}"' if figure_only else ''
            code_link = '' if figure_only else f' data-code-url="#example-{name}"'
            visual = (f'<figure{anchor} class="documentation-figure handbook-output{size_class}"><a href="{image}" class="figure-link"{code_link}>'
                      f'<img src="{image}" alt="{html.escape(caption, quote=True)}" width="{width}" height="{height}" loading="lazy"></a>'
                      f'<figcaption>{html.escape(caption)}</figcaption></figure>')
            return ('\n' if figure_only else fence + '\n') + visual + '\n'
        result = (output / (name + '.txt')).read_text().rstrip()
        caption = html.escape(entry['caption'][lang])
        return fence + f'\n<figure class="data-output"><figcaption>{caption}</figcaption><pre>{html.escape(result)}</pre></figure>\n'

    return EXAMPLE.sub(example, text)


def case_figure(page, example=None):
    examples = EXAMPLE.findall((WEB / 'en' / (page + '.md')).read_text())
    if example is None:
        example = examples[0] if len(examples) == 1 else page
    if example not in examples:
        raise ValueError(f'{page}: missing complete example {example}')
    return example


def case_gallery(lang, base):
    pages = {p['slug']: p for p in json.loads((WEB / 'pages.json').read_text())}
    home = json.loads((WEB / 'home.json').read_text())
    titles = {module['slug']: module['title'][lang] for module in home['modules']}
    specs = manifest()
    entries = []
    for slug, guide, case in (
        ('chord', 'chord', 'case-chord'),
        ('collinear', 'collinear', 'case-collinear'),
        ('spokes', 'radial-synteny', 'case-radial'),
        ('sankey', 'sankey', 'case-sankey'),
        ('circular', 'circular', 'plasmid-duet'),
        ('circular-rings', 'circular-rings', 'case-circular-rings'),
        ('dotplot', 'dotplot', 'case-dotplot'),
        ('grid', 'grid-guide', 'case-grid'),
        ('fusion', 'fusion', 'case-fusion'),
        ('fusion-tracks', 'fusion', 'case-fusion-tracks'),
    ):
        if case not in pages:
            continue
        key = case_figure(case)
        title = html.escape(titles.get(slug, pages[case]['title'][lang]))
        caption = html.escape(specs[key]['caption'][lang], quote=True)
        label = html.escape(pages[case]['title'][lang])
        action = '阅读本坐标教程' if lang == 'zh' else 'Open coordinate guide'
        entries.append(f'<section class="gallery-card"><h2 id="gallery-{slug}">{title}</h2>'
                       f'<a href="{case}.html"><img loading="lazy" src="{base}/handbook/{key}.png" alt="{caption}"></a>'
                       f'<p><a href="{case}.html">{label}</a></p><a href="{guide}.html">{action}</a></section>')
    return '<div class="handbook-gallery">' + ''.join(entries) + '</div>'


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description='Print the runnable English example used by the website.')
    parser.add_argument('example', choices=manifest())
    parser.add_argument('--plan', action='store_true', help='Print sequential chunks and their observations as JSON')
    args = parser.parse_args()
    print(json.dumps(execution_plan(args.example)) if args.plan else displayed_source(args.example, 'en'))
