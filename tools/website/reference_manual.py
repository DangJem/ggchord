"""Render the paired v0.50.0 API manual into the documentation site."""
import argparse
import hashlib
import html
import json
import os
import re
import shutil
import subprocess
import textwrap
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

from local_paths import use_local_temp
from . import ROOT
from .example_text import localize_r

SOURCE = ROOT / 'website/reference-manual'
ASSETS = ROOT / 'website/assets'
LOCALES = ('en', 'zh')
NATIVE = {'facet_null', 'facet_wrap', 'facet_grid'}
LABELS = {
    'en': dict(reference='API reference',
        usage='Usage', arguments='Arguments', flexible='[Flexible parameter]',
        purpose='Description', value='Return value', details='Behavior', errors='Errors',
        roles='Data roles and aesthetics', examples='Examples', related='See also',
        source='Native ggplot2', filter='Filter by function name or purpose',
        console='Console output', figure='Plot from the example for',
        upstream='Native ggplot2 tools',
        archived='Historical API address', current='Open the current API reference'),
    'zh': dict(reference='API 参考',
        usage='调用形式', arguments='参数', flexible='【支持灵活参数】',
        purpose='说明', value='返回值', details='行为规则', errors='错误与限制',
        roles='数据角色与视觉映射', examples='示例', related='相关接口',
        source='原生 ggplot2', filter='按函数名或用途筛选',
        console='控制台输出', figure='示例绘图',
        upstream='原生 ggplot2 工具',
        archived='历史 API 地址', current='打开当前 API 参考'),
}
FLEXIBLE_LINKS = {
    'sequence': '../parameters.html#scalar', 'axis': 'layout_dotplot.html#ref-details',
    'strand': '../parameters.html#width', 'strand-offset': '../parameters.html#strand',
    'fixed-label': '../parameters.html#scope', 'band': '../parameters.html#scope',
    'position': 'position_offset.html#ref-details',
}
UPSTREAM = (
    ('aes(), after_stat()', 'aes_eval.html'), ('vars()', 'vars.html'),
    ('scale_*()', 'index.html#scales'), ('guides()', 'guides.html'),
    ('position_*()', 'layer_positions.html'), ('theme()', 'theme.html'),
    ('labs()', 'labs.html'), ('ggplot()', 'ggplot.html'), ('ggsave()', 'ggsave.html'),
)


def read(path):
    return json.loads(path.read_text(encoding='utf-8'))


def write(path, content):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content, encoding='utf-8')


def write_json(path, data):
    write(path, json.dumps(data, ensure_ascii=False, indent=2) + '\n')


def link(href, name):
    return f'<a href="{html.escape(href, quote=True)}">{html.escape(name)}</a>'


def code(s):
    return f'<code>{html.escape(s)}</code>'


@lru_cache(maxsize=1)
def feature_presets():
    # Preserve the named placement vector as a JSON object, even for a single location.
    script = """
        source("R/feature-shape-presets.R")
        entries <- lapply(ggchord_feature_presets, function(spec) {
          spec$placement <- as.list(spec$placement)
          spec$parameters <- as.list(spec$parameters)
          spec
        })
        cat(jsonlite::toJSON(entries, auto_unbox = TRUE))
    """
    output = subprocess.check_output(['Rscript', '--vanilla', '-e', script], cwd=ROOT, text=True)
    return json.loads(output)


def feature_preset_documentation(locale, arguments):
    presets = feature_presets()
    topic = locale['topics']['shape_spec']
    labels = topic['preset_table']
    separator = labels['separator']
    table = [labels['headers'], ['---'] * len(labels['headers'])]
    for name, spec in presets.items():
        parts = ' / '.join(f'`{spec[part + "_shape"]}`' for part in ('body', 'head', 'tail'))
        locations = separator.join(labels['placement'][role] for role in spec['placement'].values())
        parameters = separator.join(
            f'`{"short_span" if param == "short_feature" else param}`' for param in spec['parameters']
        )
        for rule in ('width_rule', 'length_rule'):
            if spec[rule] != 'adjustable':
                parameters += '<br>' + labels['rules'][rule][spec[rule]]
        table.append([f'`{name}`', parts, locations, parameters])
    rendered = '\n'.join('| ' + ' | '.join(row) + ' |' for row in table)
    topic['details'] = topic['details'].replace('{{feature-preset-table}}', rendered)
    terms = separator.join(f'`"{name}"`' for name in presets)
    row = topic['arguments'][arguments.index(['name'])]
    row['description'] = row['description'].replace('{{feature-preset-names}}', terms)


def topic_digests(en_locale):
    return {
        key: hashlib.sha256(
            json.dumps(en_locale['topics'][key], sort_keys=True, ensure_ascii=False).encode('utf-8')
        ).hexdigest()
        for key in en_locale['topics']
    }


def load():
    structure = read(SOURCE / 'structure.json')
    locales = {lang: read(SOURCE / f'{lang}.json') for lang in LOCALES}
    digest = hashlib.sha256((SOURCE / 'en.json').read_bytes()).hexdigest()
    if locales['zh']['source_sha256'] != digest:
        raise ValueError('The Han reference requires review against the current English source')
    recorded_topics = locales['zh'].get('topic_sha256')
    if not isinstance(recorded_topics, dict):
        raise ValueError('The Han reference must record topic-level English source SHA-256 digests')
    expected_topics = topic_digests(locales['en'])
    stale_topics = [k for k in expected_topics if recorded_topics.get(k) != expected_topics[k]]
    extra_topics = sorted(set(recorded_topics) - set(expected_topics))
    if stale_topics or extra_topics:
        raise ValueError(
            f'The Han reference topic_sha256 is out of date (stale={stale_topics[:8]}, extra={extra_topics[:8]})'
        )
    for locale in locales.values():
        feature_preset_documentation(locale, structure['topics']['shape_spec']['arguments'])
    topics = structure['topics']
    exports = set(re.findall(r'^export\(([^)]+)\)', (ROOT / 'NAMESPACE').read_text(), re.M))
    if set(topics) != exports | NATIVE:
        raise ValueError(f'Reference inventory mismatch: {sorted(set(topics) ^ (exports | NATIVE))}')
    subprocess.run(
        ['Rscript', '--vanilla', 'tools/website/check-reference-signatures.R'],
        cwd=ROOT, check=True)
    grouped = [topic for group in structure['groups'].values() for topic in group['topics']]
    if len(grouped) != len(set(grouped)) or set(grouped) != set(topics):
        raise ValueError('Each reference topic must appear in exactly one category')
    families = read(SOURCE / 'families.json')
    members = [name for names in families.values() for name in names]
    owners = {name: primary for primary, names in families.items() for name in names}
    if sorted(members) != sorted(topics):
        raise ValueError('Each API must belong to exactly one family')
    categories = {name: group for group, record in structure['groups'].items() for name in record['topics']}
    for group, record in structure['groups'].items():
        sections = record.get('sections', {})
        if sections:
            heads = list(dict.fromkeys(owners[name] for name in record['topics']))
            if [head for entries in sections.values() for head in entries] != heads:
                raise ValueError(f'{group}: index sections must list every family once in reading order')
        section_links = record.get('section_links', {})
        if any(section not in sections or any(name not in topics for name in links)
               for section, links in section_links.items()):
            raise ValueError(f'{group}: invalid section links')
        for language, locale in locales.items():
            if set(locale['groups'][group].get('sections', {})) != set(sections):
                raise ValueError(f'{language}/{group}: missing index section translations')
            if set(locale['groups'][group].get('section_links', {})) != set(section_links):
                raise ValueError(f'{language}/{group}: missing section link labels')
        shortcuts = record.get('shortcuts', [])
        if len(shortcuts) != len(set(shortcuts)) or any(
                name not in topics or categories[name] == group for name in shortcuts):
            raise ValueError(f'{group}: invalid cross-category reference entries')
    for primary, names in families.items():
        if primary != names[0] or len({categories[name] for name in names}) != 1:
            raise ValueError(f'{primary}: invalid family landing page or mixed categories')
    structure['families'] = families
    previous = structure['previous_family_members']
    if any(head not in topics or any(member not in topics or member == head or member in families.get(head, [])
                                    for member in members)
           for head, members in previous.items()):
        raise ValueError('Former family members must have moved to another article')
    articles = structure['articles']
    if set(articles) != {head for head, names in families.items() if len(names) > 1}:
        raise ValueError('Each multi-function family needs one shared article')
    for head, spec in articles.items():
        featured = spec['featured_examples']
        if (not featured or len(set(featured)) != len(featured) or
                not set(featured) <= set(families[head]) or not set(spec['related']) <= set(topics)):
            raise ValueError(f'{head}: invalid family examples or related links')
        rule_fields = spec.get('member_rules', {})
        if rule_fields is not True and (
                not isinstance(rule_fields, dict) or not set(rule_fields) <= set(families[head]) or
                any(not isinstance(fields, list) or not set(fields) <= {'details', 'errors'}
                    or len(fields) != len(set(fields)) for fields in rule_fields.values())):
            raise ValueError(f'{head}: invalid member rule selection')
    for lang, locale in locales.items():
        if set(locale['families']) != set(families) or not all(locale['families'].values()):
            raise ValueError(f'{lang}: missing API family titles')
        if not locale['description'].strip():
            raise ValueError(f'{lang}: missing reference introduction')
        if set(locale['groups']) != set(structure['groups']) or set(locale['topics']) != set(topics):
            raise ValueError(f'{lang}: categories or topics missing')
        if any(not locale['groups'][group].get('shortcut_title')
               for group, spec in structure['groups'].items() if spec.get('shortcuts')):
            raise ValueError(f'{lang}: missing title for an index shortcut row')
        if set(locale['articles']) != set(articles):
            raise ValueError(f'{lang}: shared articles missing')
        for head, article in locale['articles'].items():
            members = families[head]
            arguments = {key for name in members for key in topics[name]['defaults']}
            notes = article.get('examples', {})
            arguments_here = article.get('arguments', {})
            related_notes = article.get('related_notes')
            if related_notes is not None and (
                    not isinstance(related_notes, dict) or
                    set(related_notes) != set(locales['en']['articles'][head].get('related_notes', {})) or
                    not set(related_notes) <= set(articles[head]['related']) or
                    any(not isinstance(v, str) or not v.strip() for v in related_notes.values())):
                raise ValueError(f'{lang}/{head}: invalid or mismatched shared article related_notes')
            if (set(notes) != set(locales['en']['articles'][head].get('examples', {})) or
                    not set(notes) <= set(members) or
                    set(arguments_here) != set(locales['en']['articles'][head].get('arguments', {})) or
                    not set(arguments_here) <= arguments or
                    not all(article[field].strip() for field in ('intro', 'details')) or
                    not all(note['title'].strip() for note in notes.values()) or
                    not all(entry.strip() for entry in arguments_here.values())):
                raise ValueError(f'{lang}/{head}: incomplete or mismatched shared article')
        for key, part in topics.items():
            body = locale['topics'][key]
            cues = body.get('example_steps', [])
            if (len(cues) != len(locales['en']['topics'][key].get('example_steps', [])) or
                    any(not cue.strip() for cue in cues)):
                raise ValueError(f'{lang}/{key}: incomplete example walkthrough')
            topic_rel_notes = body.get('related_notes')
            if topic_rel_notes is not None and (
                    not isinstance(topic_rel_notes, dict) or
                    set(topic_rel_notes) != set(locales['en']['topics'][key].get('related_notes', {})) or
                    not set(topic_rel_notes) <= set(part['related']) or
                    any(not isinstance(v, str) or not v.strip() for v in topic_rel_notes.values())):
                raise ValueError(f'{lang}/{key}: invalid or mismatched related_notes')
            if not re.fullmatch(r'[a-z][a-z0-9_]+', key) or not set(part['related']) <= set(topics):
                raise ValueError(f'{key}: invalid topic identity or related link')
            if not part['usage'].startswith(('ggplot2::' if part['native'] else '') + key + '('):
                raise ValueError(f'{key}: invocation does not match topic')
            if not part['examples'].strip() or not all(body[field].strip() for field in
                    ('title', 'intro', 'value', 'details')):
                raise ValueError(f'{lang}/{key}: example or core prose missing')
            if any(not isinstance(body.get(field), str) for field in ('errors', 'example_setup')):
                raise ValueError(f'{lang}/{key}: missing example setup or error text')
            if len(body['arguments']) != len(part['arguments']) or not all(
                    row['description'].strip() and row['format'].strip() for row in body['arguments']):
                raise ValueError(f'{lang}/{key}: argument descriptions missing')
            for keys, row in zip(part['arguments'], body['arguments']):
                covered = row.get('in_prose', [])
                if not set(covered) <= {'format', 'default'} or len(covered) != len(set(covered)):
                    raise ValueError(f'{lang}/{key}: unknown or repeated parameter contract fields')
                if 'default' in covered and any(not part['defaults'][arg] or
                        part['defaults'][arg] not in row['description'] for arg in keys):
                    raise ValueError(f'{lang}/{key}: the stated default must be present in the explanation of {keys}')
            if len(body['roles']) != len(part['roles']) or not all(body['roles']):
                raise ValueError(f'{lang}/{key}: data roles missing')
            if not all(re.fullmatch(r'(?:[A-Za-z_.][A-Za-z_.0-9]*|\.\.\.)', name)
                       for row in part['arguments'] for name in row):
                raise ValueError(f'{key}: invalid parameter name')
            if set(part['defaults']) != {name for row in part['arguments'] for name in row}:
                raise ValueError(f'{key}: parameter defaults differ from the argument list')
            if not part['native'] and not re.search(rf'(?<![A-Za-z0-9_.]){re.escape(key)}(?![A-Za-z0-9_.])', part['examples']):
                raise ValueError(f'{key}: example code must invoke or reference {key}() itself')
    for primary, members in families.items():
        seen_examples = {}
        for name in members:
            normalized = re.sub(r'\s+', ' ', topics[name]['examples']).strip()
            if normalized in seen_examples:
                raise ValueError(
                    f'{primary}: duplicate example code shared by {seen_examples[normalized]} and {name}'
                )
            seen_examples[normalized] = name
    return structure, locales


@lru_cache(maxsize=4096)
def markdown(text, pandoc):
    # Historical topic URLs resolve to their section on the family page.
    text = re.sub(r'\]\(#api-([a-z0-9_]+)\)', r'](\1.html)', text)
    return subprocess.check_output(
        [pandoc, '--from=markdown+pipe_tables', '--to=html5', '--wrap=none'],
        input=text, text=True)


def section(id, title, body, level=2):
    return f'<section aria-labelledby="{id}"><h{level} id="{id}">{html.escape(title)}</h{level}>{body}</section>'


def snippet(markup, kind, caption):
    # Keep the prepared token spans through pkgdown's article rendering pass.
    return (f'<div class="code-panel" data-code-kind="{kind}">'
            f'<div class="code-toolbar">{html.escape(caption)}</div><pre class="downlit"><code>{markup}'
            '</code></pre></div>')


def topic_link(topic, owners):
    return f'<a href="{owners[topic]}.html#api-{topic}">{code(topic + "()")}</a>'


def invocation(topic):
    name = topic['usage'].split('(', 1)[0]
    lines = [f'  {key} = {value}' if value else f'  {key}'
             for key, value in topic['defaults'].items()]
    return name + '(\n' + ',\n'.join(lines) + '\n)' if lines else name + '()'


def member_prefix(name, primary):
    return '' if name == primary else name + '-'


def parameter_anchor(key):
    return 'para-ellipsis' if key == '...' else 'parameter-' + key


def anchors(ids):
    return ''.join(f'<span id="{id}"></span>' for id in ids)


def prepare_examples(structure):
    imports = structure['setup'].strip().split('\n\n', 1)[0]
    blocks = {match[1]: match[0].strip()
              for match in re.finditer(r'^([A-Za-z0-9_]+) <- (.*?)(?=^[A-Za-z0-9_]+ <- |\Z)',
                                       structure['setup'], re.M | re.S)}
    scripts = {}
    for topic, page in structure['topics'].items():
        names = page.get('example_fixtures', [])
        if names != [name for name in blocks if name in names]:
            raise ValueError(f'{topic}: fixtures must be unique and in setup order')
        libraries = [imports, *(f'library({pkg})' for pkg in page.get('example_packages', []))]
        example = page['examples']
        if '{{interval-presets}}' in example:
            kinds = [json.dumps(name) for name, spec in feature_presets().items()
                     if 'interval' in spec['placement']]
            formatted = textwrap.fill(', '.join(kinds), width=72, subsequent_indent='  ')
            example = example.replace('{{interval-presets}}', formatted)
        scripts[topic] = '\n\n'.join(['\n'.join(libraries), *(blocks[name] for name in names),
                                      example]) + '\n'
    return scripts


def prune_reference_assets(folder, keep):
    for pattern in ('*.R', '*-[0-9][0-9].png'):
        for path in folder.glob(pattern):
            if path.name not in keep:
                path.unlink()


def render_examples(assets, structure, cache=None, environment=None):
    scripts = prepare_examples(structure)
    from site_cache import inputs as cache_inputs, key as cache_key
    identity = dict(runtime=cache_key(environment), scripts=scripts,
                    inputs=cache_inputs(list((ROOT/'R').iterdir()) +
                        list((ROOT/'data').glob('*')) +
                        [p for folder in ('examples', 'inst') for p in (ROOT/folder).rglob('*') if p.is_file()] +
                        [ROOT/'DESCRIPTION', ROOT/'NAMESPACE',
                         Path(__file__),
                         ROOT/'tools/website/render-reference-examples.R',
                         ROOT/'website/r-comments-zh.json']))
    cached = assets / '.cached-reference'
    if cache is not None and cache.restore('reference-examples', identity, cached):
        results = read(cached/'results.json')
        folder = assets/'reference-examples'
        folder.mkdir(exist_ok=True)
        for figure in cached.glob('*.png'):
            shutil.copy2(figure, folder/figure.name)
        shutil.rmtree(cached)
        return results
    with TemporaryDirectory(prefix='ggchord-reference-examples-') as temporary:
        staging = Path(temporary)
        generated = staging / 'output'
        generated.mkdir()
        topics = {
            name: dict(signature=invocation(topic), sources={lang: localize_r(scripts[name], lang) for lang in LOCALES})
            for name, topic in structure['topics'].items()}
        jobs = int(os.environ.get('GGCHORD_REFERENCE_JOBS') or os.environ.get('GGCHORD_RENDER_JOBS') or '1')
        if jobs < 1:
            raise ValueError('GGCHORD_REFERENCE_JOBS must be a positive integer')
        partitions = [list(topics)[index::jobs] for index in range(min(jobs, len(topics)))]

        def render_partition(partition):
            folder = staging / partition[0]
            folder.mkdir()
            inputs = folder / 'inputs.json'
            outputs = folder / 'output'
            write_json(inputs, dict(topics={name: topics[name] for name in partition}))
            subprocess.run(['Rscript', '--vanilla', 'tools/website/render-reference-examples.R',
                            str(inputs), str(outputs)], cwd=ROOT, check=True)
            return outputs, read(outputs / 'results.json')

        with ThreadPoolExecutor(max_workers=len(partitions)) as executor:
            batches = list(executor.map(render_partition, partitions))
        errors = {name: detail for _, batch in batches for name, detail in
                  (batch['errors'].items() if batch['errors'] else [])}
        if errors:
            raise RuntimeError('API examples failed:\n' + '\n'.join(
                f'{name}: {errors[name]}' for name in topics if name in errors))
        combined = {name: entry for _, batch in batches for name, entry in batch['topics'].items()}
        results = {key: batches[0][1][key] for key in ('width', 'height')}
        results['topics'] = {name: combined[name] for name in topics}
        for outputs, _ in batches:
            for figure in outputs.glob('*.png'):
                shutil.copy2(figure, generated / figure.name)
        write_json(generated / 'results.json', results)
        folder = assets / 'reference-examples'
        folder.mkdir(parents=True, exist_ok=True)
        figures = {figure for entry in results['topics'].values()
                   for step in entry['steps'] for figure in step['figures']}
        prune_reference_assets(folder, figures)
        for figure in figures:
            shutil.copy2(generated / figure, folder / figure)
        if cache is not None:
            cache.stage('reference-examples', identity, generated)
    return results


def console_colours(value):
    """Keep the R console's exact text and column widths when showing colours."""
    def paint(match):
        token = match.group()
        rgb = [int(token[i:i + 2], 16) / 255 for i in (1, 3, 5)]
        opacity = int(token[7:], 16) / 255 if len(token) == 9 else 1
        # Alpha samples sit on a white backing in both site themes.
        channels = [c * opacity + 1 - opacity for c in rgb]
        linear = [c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4
                  for c in channels]
        luminance = sum(c * w for c, w in zip(linear, (0.2126, 0.7152, 0.0722)))
        ink = '#000' if luminance > 0.179 else '#fff'
        return (f'<span class="colour-sample" style="--sample:{token};--ink:{ink}">'
                f'{token}</span>')

    return re.sub(r'(?<![\w#])#(?:[0-9a-fA-F]{8}|[0-9a-fA-F]{6})(?!\w)',
                  paint, html.escape(value, quote=False))


def example_content(output, name, lang, cues):
    rendered = output['topics'][name]
    titles = LABELS[lang]
    blocks = [f'<div class="reference-example" id="source-{name}">']
    if cues and len(cues) != len(rendered['steps']):
        raise ValueError(f'{lang}/{name}: expected {len(cues)} explained steps, got {len(rendered["steps"])}')
    for index, step in enumerate(rendered['steps']):
        if cues:
            blocks.append(f'<p class="example-step-intro">{html.escape(cues[index])}</p>')
        blocks.append(snippet(step['code'][lang], 'r', titles['examples']))
        if step['console']:
            blocks.append(f'<figure class="data-output"><figcaption>{titles["console"]}</figcaption>'
                          f'<pre class="downlit"><code>{console_colours(step["console"])}</code></pre></figure>')
        for figure in step['figures']:
            caption = html.escape(f'{titles["figure"]} {name}()', quote=True)
            image = '../../assets/reference-examples/' + figure
            blocks.append(f'<figure class="documentation-figure"><a class="figure-link" href="{image}" '
                          f'data-code-url="#source-{name}"><img loading="lazy" src="{image}" alt="{caption}" '
                          f'width="{output["width"]}" height="{output["height"]}"></a>'
                          f'<figcaption>{caption}</figcaption></figure>')
    return ''.join(blocks) + '</div>'


def example_search(url, name, title, anchor, lang, note):
    return dict(url=f'{url}#{anchor}', kind='tool', title=f'{name}() · {title}',
                keywords=f'{name} {LABELS[lang]["examples"]}', summary=note, text=note,
                queries=[f'{name} {word}' for word in ('example', 'examples', '示例')])


def rule_search(url, name, anchor, lang, summary, prose):
    return dict(url=f'{url}#{anchor}', kind='tool', title=f'{name}() · {LABELS[lang]["details"]}',
                keywords=name, summary=summary, text=prose,
                queries=[f'{name} {word}' for word in ('behavior', 'rules', '规则', '行为规则')])


def bookmark_moves(structure, locale, primary, owners):
    # Match member bookmarks from the old landing page to their current
    # targets. The old landing page can now be a function alias itself.
    moves = {}
    for name in structure['previous_family_members'].get(primary, []):
        part, body = structure['topics'][name], locale['topics'][name]
        prefix = member_prefix(name, primary)
        target = owners[name]
        target_prefix = member_prefix(name, target)
        moves['api-' + name] = f'{target}.html#api-{name}'
        sections = ['purpose', 'description', 'usage', 'value', 'details', 'examples', 'related']
        moves['example-' + name] = f'{target}.html#{target_prefix}ref-examples'
        if part['arguments']:
            sections.append('arguments')
        if part['roles'] or target in structure['articles']:
            sections.append('roles')
        if body['errors'] or target in structure['articles']:
            sections.append('errors')
        fragments = ['ref-' + key for key in sections]
        for key in part['defaults']:
            fragments.append(parameter_anchor(key))
            if key != '...':
                fragments.append('arg-' + key)
        moves.update({prefix + anchor: f'{target}.html#{target_prefix}{anchor}' for anchor in fragments})
    retired = structure.get('retired_family_members', {}).get(primary, [])
    if retired:
        migrations = read(ROOT / 'website/page-migrations.json')
        for name in retired:
            mapping = migrations[f'reference/{name}.html']
            moves['api-' + name] = mapping[''].removeprefix('reference/')
            moves.update({f'{name}-{anchor}': dest.removeprefix('reference/')
                          for anchor, dest in mapping.items() if anchor})
            moves['example-' + name] = mapping['ref-examples'].removeprefix('reference/')
    return moves


def render_bookmark_moves(moves):
    if not moves:
        return ''
    return ('<script data-reference-bookmarks>(function redirectReferenceBookmark(){'
            f'const targets={json.dumps(moves, separators=(",", ":"))};'
            'function redirect(){const hash=location.hash.slice(1);'
            'if(Object.hasOwn(targets,hash))location.replace(targets[hash]);}'
            'redirect();addEventListener("hashchange",redirect);})();</script>')


def member_notes(uses, members, pandoc):
    by_description = {}
    for name, description in uses.items():
        if description.strip():
            by_description.setdefault(description, []).append(name)
    parts = []
    for description, names in by_description.items():
        body = markdown(description, pandoc).strip()
        if names != members:
            labels = ', '.join(code(name + '()') for name in names)
            owner = f'<span class="argument-owners">{labels}</span> '
            body = body.replace('<p>', '<p>' + owner, 1) if body.startswith('<p>') else owner + body
        parts.append(body)
    return ''.join(parts)


def argument_definition(declarations, members, lang, pandoc):
    """Put the explanation first and name owners only where their rules differ."""
    by_description = {}
    for function, key, default, param in declarations:
        by_description.setdefault(param['description'], []).append((function, key, default, param))

    def scope(entries, key_names=False):
        names = dict.fromkeys(key if key_names else name for name, key, _, _ in entries)
        return '<span class="argument-owners">' + ', '.join(
            code(name if key_names else name + '()') for name in names) + '</span>'

    def contract(entries, form, default, covered, owner=''):
        names = ' '.join(dict.fromkeys(row[0] for row in entries))
        keys = ' '.join(dict.fromkeys(row[1] for row in entries))
        attrs = (f'data-functions="{names}" data-parameters="{keys}" '
                 f'data-format="{html.escape(form, quote=True)}" data-default="{html.escape(default, quote=True)}"')
        parts = []
        if form and 'format' not in covered:
            parts.append(html.escape(form))
        if keys != '...' and 'default' not in covered:
            parts.append((('默认值 ' if lang == 'zh' else 'Default ') + code(default)) if default else
                         ('无默认值' if lang == 'zh' else 'No default'))
        content = ' · '.join(parts)
        if content and owner:
            content = owner + ' ' + content
        return f'<span class="argument-contract" {attrs}>{content}</span>', bool(content)

    blocks = []
    for description, entries in by_description.items():
        owners = list(dict.fromkeys(row[0] for row in entries))
        variants = {}
        for row in entries:
            form = re.split(r'\s*[;；]\s*(?:default\b|默认)', row[3]['format'], flags=re.I)[0].strip()
            covered = tuple(sorted(row[3].get('in_prose', [])))
            variants.setdefault((form, row[2], covered), []).append(row)
        visible = []
        markers = []
        # Several functions can share every rule except their default value.
        # Print a common input form once and reserve their names for the differences.
        forms = {form for form, _, covered in variants if 'format' not in covered}
        common_form = next(iter(forms)) if len(forms) == 1 and len(variants) > 1 else None
        if common_form:
            visible.append(html.escape(common_form))
        for (form, default, covered), rows in variants.items():
            owner = ''
            if len(variants) > 1:
                owner = scope(rows, key_names=len(owners) == 1 and len({r[1] for r in entries}) > 1)
            embedded = set(covered)
            if form == common_form:
                embedded.add('format')
            note, printed = contract(rows, form, default, embedded, owner)
            (visible if printed else markers).append(note)
        prefix = ''
        if owners != members and (len(variants) == 1 or len(owners) == 1):
            prefix = scope(entries) + ' '
        suffix = ''.join(markers)
        if visible:
            suffix += ' <span class="argument-spec">' + ' · '.join(visible) + '</span>'
        body = markdown(description, pandoc).strip()
        if prefix:
            body = body.replace('<p>', '<p>' + prefix, 1) if body.startswith('<p>') else prefix + body
        if suffix:
            body = body[:-4] + suffix + '</p>' if body.endswith('</p>') else body + suffix
        blocks.append(f'<div class="argument-description">{body}</div>')
    return ''.join(blocks)


def family_behavior(members, plan, article, topics, pandoc):
    """Show shared prose once and put each legacy member bookmark on its own rule."""
    def paragraphs(text):
        return [p.strip() for p in text.split('\n\n') if p.strip()]

    shared = paragraphs(article['details'])
    fields = plan.get('member_rules', {})
    uses = {}
    by_member = {}
    for name in members:
        include = ('details', 'errors') if fields is True else fields.get(name, ())
        by_member[name] = {}
        for field in include:
            content = paragraphs(topics[name][field])
            by_member[name][field] = [p for p in content if p not in shared]
            for p in by_member[name][field]:
                if name not in uses.setdefault(p, []):
                    uses[p].append(name)

    # Group paragraphs that apply to exactly the same functions. When an
    # error is shared, its old bookmark travels with the shared explanation.
    groups = {}
    for paragraph, names in uses.items():
        groups.setdefault(tuple(names), []).append(paragraph)
    aliases = {group: [] for group in groups}
    aliases[()] = []
    for name in members:
        notes = by_member[name]
        for key, fields_here in [('details', ('details', 'errors')), ('errors', ('errors', 'details'))]:
            paragraphs_here = next((notes[f] for f in fields_here if notes.get(f)), [])
            scopes = [tuple(uses[p]) for p in paragraphs_here]
            target = min(scopes, key=len) if scopes else ()
            aliases[target].append(name+'-ref-'+key)
            if key=='errors' and name==members[0]:
                aliases[target].append('ref-errors')

    result = anchors(aliases[()]) + markdown(article['details'], pandoc)
    groups_all = tuple(members)
    if groups_all in groups:
        result += anchors(aliases[groups_all]) + markdown('\n\n'.join(groups.pop(groups_all)), pandoc)
    if groups:
        rows = []
        for group, notes in groups.items():
            labels = ' '.join(code(name+'()') for name in group)
            rows.append('<dt>'+anchors(aliases[group])+labels+'</dt><dd>'+
                        markdown('\n\n'.join(notes), pandoc)+'</dd>')
        result += '<dl class="reference-rules">'+''.join(rows)+'</dl>'
    indexed = {name: '\n\n'.join([*shared, *(p for p, owners in uses.items() if name in owners)])
               for name in members}
    return result, indexed


def render_related_list(targets, owners, notes, pandoc):
    """Render cross-links with practical pairing notes, or skip bare filler lists."""
    items = []
    for name in targets:
        if notes is not None and name not in notes:
            continue
        item = topic_link(name, owners)
        if notes and notes.get(name):
            note = markdown(notes[name], pandoc).strip()
            if note.startswith('<p>') and note.endswith('</p>'):
                note = note[3:-4]
            item += ' — ' + note
        items.append(f'<li>{item}</li>')
    return items


def render_shared_article(primary, structure, locale, lang, owners, output, flexible, pandoc):
    members = structure['families'][primary]
    plan = structure['articles'][primary]
    article = locale['articles'][primary]
    topics = structure['topics']
    titles = LABELS[lang]
    url = f'reference/{primary}.html'
    prefixes = {name: member_prefix(name, primary) for name in members}
    search = []
    signatures, examples = [], {}
    arguments, roles = {}, {}

    details, member_rules = family_behavior(members, plan, article, locale['topics'], pandoc)
    for name, prefix in prefixes.items():
        shared = topics[name]
        text = locale['topics'][name]
        signatures.append(f'<span class="reference-signature" data-api-signature="{name}" id="api-{name}">' +
                          (anchors([prefix + 'ref-usage']) if prefix else '') +
                          output['topics'][name]['signature'] + '</span>')
        note = article.get('examples', {}).get(name, {
            'title': text['title'], 'description': text['example_setup']})
        example_id = prefix + 'ref-examples' if prefix else 'example-' + name
        example_note = note.get('description') or text['example_setup'] or text['intro']
        lead = markdown(example_note, pandoc) if example_note else ''
        alias = anchors(['example-' + name]) if prefix else ''
        body = example_content(output, name, lang, text.get('example_steps'))
        examples[name] = section(example_id, note['title'], alias + lead + body, level=3)
        search.append(example_search(url, name, note['title'], example_id, lang,
                                     example_note or text['intro']))
        search.append(dict(url=f'{url}#api-{name}', title=f'{name}() — {text["title"]}',
                           kind='function', summary=text['intro'], text=article['intro'],
                           keywords=' '.join([name, locale['families'][primary], *shared['defaults']]),
                           queries=[name, name + '()']))
        search.append(rule_search(url, name, name+'-ref-details', lang, text['intro'], member_rules[name]))
        by_key = {key: param for keys,param in zip(shared['arguments'], text['arguments']) for key in keys}
        for key in shared['defaults']:
            arguments.setdefault(key, {})[name] = by_key[key]
        for role, description in zip(shared['roles'], text['roles']):
            roles.setdefault(role, {})[name] = description

    rows = []
    for key, uses in arguments.items():
        override = article.get('arguments', {}).get(key)
        term_ids = []
        kinds = {}
        for name in uses:
            member_description = override or uses[name]['description']
            summary = ' '.join(html.unescape(re.sub(r'<[^>]*>', ' ',
                                                   markdown(member_description, pandoc))).split())
            prefix = prefixes[name]
            anchor = prefix + parameter_anchor(key)
            term_ids.append(anchor)
            if key != '...':
                term_ids.append(prefix + 'arg-' + key)
            if kind := flexible.get(name, {}).get(key):
                kinds.setdefault(kind, []).append(name)
            search.append(dict(url=f'{url}#{anchor}', kind='parameter', title=f'{name}() · {key}',
                               keywords=f'{name} {key}', text=summary, summary=summary,
                               queries=[f'{name} {key}']))
        badges = []
        for kind, names in kinds.items():
            scope = ' '.join(code(name + '()') for name in names) if names != list(uses) else ''
            badge = (f'<a class="flexible-parameter" data-flexible-kind="{kind}"'
                     f' href="{FLEXIBLE_LINKS[kind]}">{titles["flexible"]}</a>')
            badges.append(f'<span class="reference-parameter-scope">{scope}{badge}</span>' if scope else badge)
        canonical, *aliases = term_ids
        declarations = [(name, key, topics[name]['defaults'][key],
                         dict(param, description=override, in_prose=[]) if override else param)
                        for name, param in uses.items()]
        description = argument_definition(declarations, members, lang, pandoc)
        rows.append(f'<dt><span class="argument-term">{anchors(aliases)}'
                    f'<code id="{canonical}" class="argument-anchor">{html.escape(key)}</code>'
                    f'{"".join(badges)}</span></dt><dd>{description}</dd>')

    def common(key, content):
        id_ = 'ref-' + key
        aliases = [prefix + id_ for prefix in list(prefixes.values())[1:]]
        if not content:
            return anchors([id_, *aliases])
        return section(id_, titles[key], anchors(aliases) + content)

    roles_body = ''
    if overview := article.get('roles'):
        roles_body = markdown(overview, pandoc)
    elif roles:
        roles_body = '<dl class="reference-roles">' + ''.join(
            f'<dt>{html.escape(role.replace(chr(96), ""))}</dt><dd>'
            f'{member_notes(uses, members, pandoc)}</dd>'
            for role, uses in roles.items()) + '</dl>'

    value = article.get('value')
    value_body = markdown(value, pandoc) if value else member_notes(
        {name: locale['topics'][name]['value'] for name in members}, members, pandoc)

    featured = plan['featured_examples']
    sample = article.get('example_intro', '')
    order = [*featured, *(name for name in members if name not in featured)]
    example_body = (markdown(sample, pandoc) if sample else '') + ''.join(examples[name] for name in order)

    related = render_related_list(plan['related'], owners, article.get('related_notes'), pandoc)
    if related:
        related.extend(link('https://ggplot2.tidyverse.org/reference/' + name + '.html', name + '() · ggplot2')
                       for name in members if topics[name]['native'])
    intro_aliases = anchors(prefix + 'ref-' + key for prefix in prefixes.values()
                            for key in ('purpose', 'description'))
    body = (
        intro_aliases + markdown(article['intro'], pandoc) +
        section('ref-usage', titles['usage'], snippet('\n\n'.join(signatures), 'signature', titles['usage'])) +
        common('arguments', f'<dl class="reference-arguments">{"".join(rows)}</dl>' if rows else '') +
        common('roles', roles_body) +
        common('value', value_body) +
        section('ref-details', titles['details'], details) +
        section('ref-examples', titles['examples'], example_body) +
        common('related', '<ul>' + ''.join(f'<li>{item}</li>' for item in related) + '</ul>' if related else '')
    )
    return f'<div data-api-article="{primary}">{body}</div>', search


def render_articles(root, pages, navigation_site):
    # Use the same pkgdown shell and navigation finalizer as the other chapters.
    with TemporaryDirectory(prefix='ggchord-reference-') as temporary:
        staging = Path(temporary)
        payload = staging / 'pages.json'
        write_json(payload, pages)
        # pkgdown protects files made by other generators. Render into a fresh
        # directory so old standalone pages cannot survive a successful build.
        options = [f'--site={staging}', f'--payload={payload}']
        for tool, flags in (('render-website.R', ['--part=articles']),
                            ('finalize-website.R', [f'--navigation-site={navigation_site}'])):
            result = subprocess.run(['Rscript', '--vanilla', f'tools/{tool}', *flags, *options],
                                    cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            if result.returncode:
                raise RuntimeError(result.stdout.rstrip())
        for lang, entries in pages.items():
            rendered = staging / lang
            target = root / lang
            target.mkdir(parents=True, exist_ok=True)
            for dependency in ('deps', 'lightswitch.js', 'pkgdown.js'):
                asset = rendered / dependency
                if asset.is_dir():
                    for source in (p for p in asset.rglob('*') if p.is_file()):
                        path = target / source.relative_to(rendered)
                        if not (navigation_site / lang / source.relative_to(rendered)).exists():
                            path.parent.mkdir(parents=True, exist_ok=True)
                            shutil.copy2(source, path)
                elif not (navigation_site / lang / dependency).exists():
                    shutil.copy2(asset, target / dependency)
            for page in entries:
                relative = page['slug'] + '.html'
                path = target / relative
                path.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(rendered / relative, path)


def index_section_anchor(group, section):
    return f'index-{group}-{section}'


def reference_section_search(structure, locale):
    records = []
    for group, spec in structure['groups'].items():
        heading = locale['groups'][group]
        for section, heads in spec.get('sections', {}).items():
            title = heading['sections'][section]
            members = [name for head in heads for name in structure['families'][head]]
            members.extend(spec.get('section_links', {}).get(section, {}))
            summary = ' · '.join(locale['families'][head] for head in heads)
            records.append(dict(kind='tool', title=title, queries=[title],
                                url='reference/index.html#' + index_section_anchor(group, section),
                                summary=summary, text=summary,
                                keywords=' '.join([heading['title'], title, *members])))
    return records


def reference_index(structure, locale, lang, owners):
    groups = locale['groups']
    titles = LABELS[lang]
    families = structure['families']

    def index_row(title, members, shortcut=False):
        links = ' '.join(topic_link(name, owners) for name in members)
        kind = ' reference-shortcuts' if shortcut else ''
        return f'<div class="reference-index-row{kind}"><dt>{title}</dt><dd>{links}</dd></div>'

    def family_index(primary):
        return index_row(link(primary + '.html', locale['families'][primary]), families[primary])

    def index_group(key, group):
        heading = groups[key]
        body = ''.join(f'<span id="{alias}"></span>' for alias in group['previous_anchors'])
        body += (f'<h2 id="family-{key}">{html.escape(heading["title"])}</h2>'
                 f'<p>{html.escape(heading["intro"])}</p>')
        if group.get('sections'):
            for slug, heads in group['sections'].items():
                label = html.escape(heading['sections'][slug])
                anchor = index_section_anchor(key, slug)
                links = group.get('section_links', {}).get(slug, [])
                related = ''
                if links:
                    caption = html.escape(heading['section_links'][slug])
                    related = '<p>' + caption + ' ' + ' '.join(topic_link(name, owners) for name in links) + '</p>'
                body += (f'<div class="reference-section" role="group" aria-labelledby="{anchor}">'
                         f'<p class="reference-section-label" id="{anchor}">{label}</p><dl>' +
                         ''.join(family_index(head) for head in heads) + '</dl>' + related + '</div>')
        else:
            heads = dict.fromkeys(owners[name] for name in group['topics'])
            body += '<dl>' + ''.join(family_index(head) for head in heads) + '</dl>'
        if group.get('shortcuts'):
            body += '<dl>' + index_row(html.escape(heading['shortcut_title']), group['shortcuts'],
                                       shortcut=True) + '</dl>'
        return f'<section class="reference-group">{body}</section>'

    contents = ''.join(index_group(key, group) for key, group in structure['groups'].items())
    nav_label = '快速跳转到功能分架' if lang == 'zh' else 'Jump to reference shelf'
    chips = ''.join(
        f'<a class="reference-group-chip" href="#family-{key}">'
        f'{html.escape(groups[key]["title"])} <span class="reference-group-count">{len(group["topics"])}</span></a>'
        for key, group in structure['groups'].items()
    )
    jump_nav = f'<nav class="reference-group-nav" aria-label="{nav_label}">{chips}</nav>'
    field = ('<div class="reference-filter" hidden><label for="reference-filter">'
             f'{titles["filter"]}</label><input id="reference-filter" type="search" autocomplete="off">'
             '<output id="reference-filter-count" aria-live="polite"></output></div>')
    upstream = '<ul>' + ''.join(
        f'<li>{link("https://ggplot2.tidyverse.org/reference/" + href, name)}</li>'
        for name, href in UPSTREAM) + '</ul>'
    body = (f'<p class="lead">{html.escape(locale["description"])}</p>' +
            field + jump_nav + contents + section('upstream', titles['upstream'], upstream))
    return dict(slug='reference/index', title=titles['reference'], body=body)


def prepare(root, pandoc, cache=None, environment=None, *, selected_families=None, example_output=None):
    """Prepare articles, search rows and evaluated examples for either build mode."""
    structure, locales = load()
    assets = root / 'assets'
    if selected_families is not None and example_output is None:
        raise ValueError('A scoped reference build requires evaluated examples for its selected families')
    output = example_output if example_output is not None else render_examples(assets, structure, cache, environment)
    search_by_language = {}
    flexible = read(ROOT / 'website/flexible-parameters.json')
    pages = {lang: [] for lang in LOCALES}
    for lang, locale in locales.items():
        topics, groups = locale['topics'], locale['groups']
        titles = LABELS[lang]
        search = []
        intro = locale['description']
        families = structure['families']
        owners = {name: primary for primary, names in families.items() for name in names}
        pages[lang].append(reference_index(structure, locale, lang, owners))
        search.append(dict(url='reference/index.html',title=titles['reference'],kind='tool',
                           summary=intro, text=' '.join(groups[k]['intro'] for k in groups),keywords='API reference'))
        search.extend(reference_section_search(structure, locale))
        for primary, members in families.items():
            if selected_families is not None and primary not in selected_families:
                continue
            moves = render_bookmark_moves(bookmark_moves(structure, locale, primary, owners))
            if primary in structure['articles']:
                body, rows = render_shared_article(primary, structure, locale, lang, owners, output, flexible, pandoc)
                pages[lang].append(dict(slug=f'reference/{primary}', title=locale['families'][primary],
                                        body=body + moves))
                search.extend(rows)
                continue
            sections = []
            for name in members:
                prefix = member_prefix(name, primary)
                url = f'reference/{primary}.html'
                shared = structure['topics'][name]
                text = topics[name]
                native = (f'<p>{link("https://ggplot2.tidyverse.org/reference/" + name + ".html", titles["source"])}</p>'
                          if shared['native'] else '')
                bodies = [native]
                def add(key, fragment):
                    if fragment:
                        bodies.append(section(prefix + 'ref-' + key, titles[key], fragment, level=3))
                add('purpose', f'<span id="{prefix}ref-description"></span>' + markdown(text['intro'], pandoc))
                rendered = output['topics'][name]
                add('usage', snippet(rendered['signature'], 'signature', titles['usage']))
                rows = []
                seen = set()
                for keys, param, original in zip(shared['arguments'], text['arguments'],
                                                 locales['en']['topics'][name]['arguments']):
                    description = markdown(param['description'], pandoc)
                    summary = ' '.join(html.unescape(re.sub(r'<[^>]*>', ' ', description)).split())
                    names = []
                    for key in keys:
                        anchor = prefix + parameter_anchor(key)
                        if key in seen:
                            names.append(code(key))
                            continue
                        seen.add(key)
                        alias = f'<span id="{prefix}arg-{key}"></span>' if key != '...' else ''
                        badge = ''
                        kind = flexible.get(name, {}).get(key)
                        if kind or re.search(r'\bflexible\b', original['format']):
                            href = FLEXIBLE_LINKS[kind] if kind else '../parameters.html#scope'
                            badge = (f'<a class="flexible-parameter" href="{href}">'
                                     f'{titles["flexible"]}</a>')
                        names.append(f'<span class="argument-term">{alias}'
                                     f'<code id="{anchor}" class="argument-anchor">{html.escape(key)}</code>'
                                     f'{badge}</span>')
                        search.append(dict(url=f'{url}#{anchor}', kind='parameter',
                                           title=f'{name}() · {key}', keywords=f'{name} {key}',
                                           text=f'{param["format"]} {summary}', summary=summary,
                                           queries=[f'{name} {key}']))
                    declarations = [(name, key, shared['defaults'][key], param) for key in keys]
                    description = argument_definition(declarations, [name], lang, pandoc)
                    rows.append(f'<dt>{", ".join(names)}</dt><dd>{description}</dd>')
                if rows:
                    add('arguments', f'<dl class="reference-arguments">{"".join(rows)}</dl>')
                if shared['roles']:
                    roles = ''.join(f'<dt>{html.escape(tag.replace(chr(96), ""))}</dt>'
                                    f'<dd>{markdown(desc,pandoc)}</dd>' for tag,desc in zip(shared['roles'], text['roles']))
                    add('roles', f'<dl class="reference-roles">{roles}</dl>')
                add('value', markdown(text['value'], pandoc))
                add('details', markdown(text['details'], pandoc))
                search.append(rule_search(url, name, prefix+'ref-details', lang, text['intro'], text['details']))
                if text['errors']:
                    add('errors', markdown(text['errors'], pandoc))
                example_note = markdown(text['example_setup'],pandoc) if text['example_setup'] else ''
                add('examples', example_note + example_content(output, name, lang, text.get('example_steps')))
                search.append(example_search(url, name, titles['examples'], prefix + 'ref-examples',
                                             lang, text['example_setup'] or text['intro']))
                rel_items = render_related_list(shared['related'], owners, text.get('related_notes'), pandoc)
                if rel_items:
                    add('related', '<ul>' + ''.join(rel_items) + '</ul>')
                else:
                    bodies.append(anchors([prefix + 'ref-related']))
                sections.append(f'<section data-api="{name}"><h2 id="api-{name}">{code(name + "()")}</h2>'
                                + ''.join(bodies) + '</section>')
                row = dict(url=f'{url}#api-{name}', title=f'{name}() — {text["title"]}',
                           kind='function', summary=text['intro'], text=text['details'],
                           keywords=' '.join([name, locale['families'][primary], *sorted(seen)]))
                row['queries'] = [name, name + '()']
                search.append(row)
            pages[lang].append(dict(slug=f'reference/{primary}', title=locale['families'][primary],
                                    body=''.join(sections) + moves))
        search_by_language[lang] = search
    version = re.search(r'^Version: (.+)$', (ROOT / 'DESCRIPTION').read_text(), re.M)[1]
    write_json(root / 'api-reference-manifest.json', {
        'version': version, 'source': structure['reference'], 'functions': len(structure['topics']) - len(NATIVE),
        'native_facets': len(NATIVE), 'categories': len(structure['groups']), 'locales': list(LOCALES),
        'families': structure['families'], 'shared_articles': list(structure['articles']),
        'topics': list(structure['topics']), 'deployment': 'local output',
    })
    write_json(root / 'reference-output.json', {
        'status': 'passed', 'topics': {
            name: dict(steps=[{key: value for key, value in step.items() if key != 'code'}
                              for step in entry['steps']],
                       figures=[figure for step in entry['steps'] for figure in step['figures']])
            for name, entry in output['topics'].items()},
    })
    return pages, search_by_language


def write_reference_redirect(out, path, destination, languages):
    mapping = destination if isinstance(destination, dict) else {'': destination}
    destination = mapping['']
    labels = ({'en': 'Version selection', 'zh': '版本选择'} if destination == 'migration.html#api'
              else {'en': 'Current documentation', 'zh': '现行文档'})
    links = []
    for lang in languages:
        relative = os.path.relpath(out/lang/destination, path.parent)
        tag = 'zh-Hans' if lang == 'zh' else 'en'
        links.append('<a lang="' + tag + '" hreflang="' + tag + '" href="' +
                     html.escape(relative, quote=True) + '">' + labels[lang] + '</a>')
    targets = {fragment: os.path.relpath(out/languages[0]/target, path.parent)
               for fragment, target in mapping.items()}
    script = ('<script>const targets=' + json.dumps(targets, separators=(',', ':')) + ';'
              'const key=location.hash.slice(1);'
              'location.replace(Object.hasOwn(targets,key)?targets[key]:targets[""]);</script>')
    tag = 'zh-Hans' if languages == ('zh',) else 'en'
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text('<!doctype html><html lang="' + tag + '"><head><meta charset="utf-8">'
                    '<title>' + labels[languages[0]] + ' · ggchord</title>' + script +
                    '</head><body><main>' + ' · '.join(links) + '</main></body></html>')


def write_family_redirects(root, families):
    # Old per-function links occur in published articles and user bookmarks.
    # A hash on those URLs belonged to the individual function's article.
    structure = read(SOURCE / 'structure.json')
    owners = {name: primary for primary, names in families.items() for name in names}
    for lang in LOCALES:
        locale = read(SOURCE / f'{lang}.json')
        for primary, members in families.items():
            for name in members[1:]:
                fallback = primary + '.html#api-' + name
                moves = bookmark_moves(structure, locale, name, owners)
                script = ('const old = location.hash.slice(1);'
                          f'const former = {json.dumps(moves, separators=(",", ":"))};'
                          f'const local = old === "example-{name}" ? "ref-examples" : old;'
                          f'const anchor = /^(ref-|arg-|parameter-|para-)/.test(local) ? "{name}-" + local : "api-{name}";'
                          f'location.replace(Object.hasOwn(former, old) ? former[old] : "{primary}.html#" + anchor);')
                title = html.escape(name + '() · ggchord')
                tag = 'zh-Hans' if lang == 'zh' else 'en'
                marker = ' data-reference-bookmarks' if moves else ''
                write(root/lang/'reference'/f'{name}.html',
                      f'<!doctype html><html lang="{tag}"><head><meta charset="utf-8">'
                      f'<title>{title}</title><script{marker}>{script}</script><noscript>'
                      f'<meta http-equiv="refresh" content="0;url={fallback}"></noscript></head>'
                      f'<body><a href="{fallback}">{name}()</a></body></html>')


def build(root):
    root = root.resolve()
    pandoc = shutil.which('pandoc')
    if not pandoc:
        raise RuntimeError('Pandoc must be on PATH to build the API reference')
    # Build and render before replacing any files in the user's local preview.
    with TemporaryDirectory(prefix='ggchord-api-update-') as temporary:
        stage = Path(temporary)
        subprocess.run(['Rscript', '--vanilla', 'tools/website/parameter-directory.R', str(ROOT),
                        str(stage/'parameter-directory.json')], cwd=ROOT, check=True)
        pages, searches = prepare(stage, pandoc)
        render_articles(stage, pages, navigation_site=root)
        manifest = read(stage/'api-reference-manifest.json')
        write_family_redirects(stage, manifest['families'])
        for lang, search in searches.items():
            search_file = root/lang/'search.json'
            previous = read(search_file) if search_file.exists() else []
            retained = [row for row in previous if not row['url'].startswith('reference/')]
            write_json(stage/lang/'search.json', retained + search)
            if not (root/lang/'index.html').exists():
                write(stage/lang/'index.html', redirect('reference/index.html'))
        # Keep unlocalized entry points, including their original fragments.
        routes_file = root/'legacy-routes.json'
        routes = read(routes_file) if routes_file.is_file() else {}
        for topic in ['index', *manifest['topics']]:
            name = f'reference/{topic}.html'
            routes[name] = 'en/' + name
            write(stage/name, redirect('../en/' + name))
        for name, mapping in read(ROOT/'website/page-migrations.json').items():
            if not name.startswith('reference/'):
                continue
            routes[name] = 'en/' + name
            for languages in [('en',), ('zh',), LOCALES]:
                prefix = languages[0] if len(languages) == 1 else ''
                destination = mapping['']
                target = Path(languages[0]) / destination.split('#', 1)[0]
                if not (stage/target).is_file() and not (root/target).is_file():
                    write_reference_redirect(stage, stage/prefix/name, 'reference/index.html', languages)
                    continue
                write_reference_redirect(stage, stage/prefix/name, mapping, languages)
        write_json(stage/'legacy-routes.json', routes)
        if not (root/'index.html').exists():
            write(stage/'index.html', redirect('en/reference/index.html'))
        for name in ('site.css', 'site.js', 'favicon.png', 'logo.webp'):
            if name in ('site.css', 'site.js') or not (root/'assets'/name).exists():
                shutil.copy2(ASSETS/name, stage/'assets'/name)
        for source in stage.rglob('*'):
            if source.is_file():
                dest = root/source.relative_to(stage)
                if dest.is_file() and dest.read_bytes() == source.read_bytes():
                    continue
                dest.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(source, dest)
        generated = stage/'assets/reference-examples'
        prune_reference_assets(root/'assets/reference-examples', {path.name for path in generated.iterdir()})
    print(f'Built {len(manifest["topics"])} API entries in {len(manifest["families"])} families per language at {root}')


def redirect(destination):
    href = html.escape(destination, quote=True)
    return (f'<!doctype html><html lang="en"><head><meta charset="utf-8"><title>ggchord API reference</title>'
            f'<script>location.replace({json.dumps(destination)} + location.hash)</script>'
            f'<noscript><meta http-equiv="refresh" content="0;url={href}"></noscript></head>'
            f'<body><a href="{href}">API reference</a></body></html>\n')


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument('--output', type=Path, default=ROOT / '.site')
    args.add_argument('--check', action='store_true')
    options = args.parse_args()
    if options.check:
        structure, _ = load()
        print(f'PASS: {len(structure["topics"])} paired API entries')
    else:
        use_local_temp()
        build(options.output)


if __name__ == '__main__':
    main()
