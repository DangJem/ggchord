"""Render independently authored R examples and their output."""
import html
import json
import re
import struct
from . import ROOT
from .example_text import localize_r

WEB = ROOT / 'website'
EXAMPLE = re.compile(r'\{\{example:([a-z0-9-]+)\}\}')
PREVIEW = re.compile(r'\{\{preview:([a-z0-9-]+)\}\}')
PREVIEW_GROUP = re.compile(r'(?:\{\{preview:[a-z0-9-]+\}\}\s*)+')
SNIPPET = re.compile(r'\{\{snippet:([a-z0-9-]+):([a-z0-9-]+)\}\}')
SECTION = re.compile(r'^[ \t]*# @section ([a-z0-9-]+)[ \t]*\n', re.M)
R_FENCE = re.compile(r'^(```(?:r|\{[^}\n]*\.r\b[^}\n]*\})[ \t]*\n)(.*?)(^```[ \t]*$)', re.M | re.S)
RECIPE = ROOT/'inst/examples/plasmid-map.R'


def displayed_source(name, lang, section=None):
    path = RECIPE if name == 'plasmid-recipe' else WEB/'examples'/(name+'.R')
    source = path.read_text()
    if section:
        sections = SECTION.split(source)[1:]
        matches = [body for key, body in zip(sections[::2], sections[1::2]) if key == section]
        if len(matches) != 1 or not matches[0].strip():
            raise ValueError(f'{name}: expected one nonempty section {section!r}')
        source = matches[0].strip('\n')
    else:
        if name == 'case-circular':
            # Place the installed recipe itself where this case loads it.
            load_recipe = ('source(system.file("examples", "plasmid-map.R", package = "ggchord", mustWork = TRUE),\n'
                           '  local = TRUE)')
            if source.count(load_recipe) != 1:
                raise ValueError('Expected one installed plasmid-map.R recipe in case-circular')
            recipe = RECIPE.read_text().strip().removeprefix('library(ggchord)\n')
            source = source.replace(load_recipe, recipe)
        source = SECTION.sub('', source).strip('\n')
    return localize_r(source, lang)


def manifest():
    return json.loads((WEB / 'handbook-examples.json').read_text())


def image_dimensions(folder, name):
    with (folder / (name + '.png')).open('rb') as image:
        image.seek(16)
        return struct.unpack('>II', image.read(8))


def expand(text, lang, base='../assets', *, output=ROOT / '.site/assets/handbook'):
    from .source_links import site_document
    from .components import manual_home
    text = site_document(text)
    text = R_FENCE.sub(lambda m: m[1] + localize_r(m[2], lang) + m[3], text)
    if '{{manualhome}}' in text:
        text = text.replace('{{manualhome}}', manual_home(lang, base))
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
    text = SNIPPET.sub(lambda match: '\n```{.r .case-snippet data-snippet="' +
                       match[1] + ':' + match[2] + '"}\n' +
                       displayed_source(match[1], lang, match[2]) + '\n```\n', text)

    def example(match):
        name = match[1]
        entry = specs[name]
        code = displayed_source(name, lang)
        kind = entry['kind']
        fence = '\n```{#example-' + name + ' .r .run-example data-example-kind="' + kind + '"}\n' + code + '\n```\n'
        if kind == 'plot':
            image = base + '/handbook/' + name + '.png'
            caption = entry.get('caption', {}).get(lang) or entry.get('label', {}).get(lang) or name
            width, height = image_dimensions(output, name)
            size_class = ' wide-output' if entry['width'] >= 10 else ''
            visual = (f'<figure class="documentation-figure handbook-output{size_class}"><a href="{image}" class="figure-link" data-code-url="#example-{name}">'
                      f'<img src="{image}" alt="{html.escape(caption, quote=True)}" width="{width}" height="{height}" loading="lazy"></a>'
                      f'<figcaption>{html.escape(caption)}</figcaption></figure>')
            return fence + '\n' + visual + '\n'
        result = (output / (name + '.txt')).read_text().rstrip()
        caption = html.escape(entry['caption'][lang])
        return fence + f'\n<figure class="data-output"><figcaption>{caption}</figcaption><pre>{html.escape(result)}</pre></figure>\n'

    return EXAMPLE.sub(example, text)


def case_figure(page):
    examples = EXAMPLE.findall((WEB / 'en' / (page + '.md')).read_text())
    if len(examples) != 1:
        raise ValueError(f'{page}: expected one complete figure')
    return examples[0]


def case_gallery(lang, base):
    pages = {p['slug']: p for p in json.loads((WEB / 'pages.json').read_text())}
    home = json.loads((WEB / 'home.json').read_text())
    titles = {key.removeprefix('home'): home['figure_titles'][key][lang]
              for key in home['modules'][0]['figures']}
    titles.update({module['slug']: module['title'][lang] for module in home['modules'][1:]})
    specs = manifest()
    entries = []
    for guide in ('chord', 'collinear', 'radial-synteny', 'sankey', 'circular', 'dotplot', 'fusion'):
        case = 'case-' + ('radial' if guide == 'radial-synteny' else guide)
        key = case_figure(case)
        title = html.escape(titles[case.removeprefix('case-')])
        caption = html.escape(specs[key]['caption'][lang], quote=True)
        label = html.escape(pages[case]['title'][lang])
        action = '试画简图' if lang == 'zh' else 'Draw a small example'
        entries.append(f'<section class="gallery-card"><h2 id="gallery-{guide}">{title}</h2>'
                       f'<a href="{case}.html"><img loading="lazy" src="{base}/handbook/{key}.png" alt="{caption}"></a>'
                       f'<p><a href="{case}.html">{label}</a></p><a href="{guide}.html">{action}</a></section>')
    return '<div class="handbook-gallery">' + ''.join(entries) + '</div>'
