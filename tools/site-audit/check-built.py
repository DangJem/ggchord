#!/usr/bin/env python3
"""Audit the actual local handbook, displayed examples, images, native help and historical URLs."""
import argparse
import copy
import hashlib
import json
import re
import struct
import sys
import subprocess
from collections import Counter
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import unquote, urljoin, urlsplit
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'tools'))
from website.handbook import SNIPPET, STEP, WEB, displayed_source, recipe_steps, step_provenance, step_source
from website.reference_manual import prepare_examples
from website.example_text import localize_r
LANGUAGES = ('en','zh')
VOID = set('area base br col embed hr img input link meta param source track wbr'.split())
BASE = 'https://local.invalid/ggchord/'
MARKER = re.compile(r'\{\{example:([a-z0-9-]+)\}\}')
PREVIEW = re.compile(r'\{\{preview:([a-z0-9-]+)\}\}')


class Document(HTMLParser):
    """A small HTML tree, preserving inline whitespace and syntax-highlighted text."""
    def __init__(self, path):
        super().__init__(convert_charrefs=True)
        self.root = ET.Element('document')
        self.stack = [self.root]
        self.feed(path.read_text())
        self.close()

    def handle_starttag(self, tag, attrs):
        element = ET.SubElement(self.stack[-1], tag, dict(attrs))
        if tag not in VOID:
            self.stack.append(element)

    def handle_startendtag(self, tag, attrs):
        ET.SubElement(self.stack[-1], tag, dict(attrs))

    def handle_endtag(self, tag):
        for index in range(len(self.stack)-1, 0, -1):
            if self.stack[index].tag == tag:
                del self.stack[index:]
                break

    def handle_data(self, content):
        elem = self.stack[-1]
        if len(elem):
            elem[-1].tail = (elem[-1].tail or '')+content
        else:
            elem.text = (elem.text or '')+content


def read(path):
    return json.loads(path.read_text())


def text(elem):
    return ''.join(elem.itertext()) if elem is not None else ''


def check_development_installation(main, commit, require, page):
    blocks = [text(code) for code in main.findall('.//pre/code')]
    installs = [block for block in blocks if 'remotes::install_' in block]
    require(len(installs) == 1, page + ': expected one installation command')
    checks = [block for block in blocks if 'packageVersion("ggchord")' in block]
    require(len(checks) == 1 and 'validate_ggchord_data' in checks[0] and 'seq_id2' in checks[0],
            page + ': missing the two-endpoint data check')
    if commit:
        require(len(installs) == 1 and f'ref <- "{commit}"' in installs[0] and
                'remotes::install_github("DangJem/ggchord", ref = ref,' in installs[0] and
                'remotes::install_local' not in installs[0],
                page + ': install command must pin the verified source commit')
        require(len(checks) == 1 and f'expected_ref <- "{commit}"' in checks[0] and
                'identical(packageDescription("ggchord")$RemoteSha, expected_ref)' in checks[0],
                page + ': check the installed source commit after restarting R')
    else:
        require(len(installs) == 1 and 'remotes::install_local' in installs[0] and
                'remotes::install_github' not in installs[0],
                page + ': local preview must use the checkout installation')


def console_text(value):
    # Template rendering removes the padding printed after table columns.
    return '\n'.join(line.rstrip(' \t') for line in value.split('\n'))


def styled(elem, css, tag=None):
    return [n for n in elem.iter(tag) if css in n.get('class','').split()]


def numbered_link(anchor):
    if anchor is None:
        return '', ''
    # A function name is split at underscores using wbr. HTML serializers
    # may indent the span children; that whitespace is not part of the name.
    anchor = copy.deepcopy(anchor)
    for token in styled(anchor, 'nav-token'):
        for node in token.iter():
            if node.text:
                node.text = re.sub(r'\s+', '', node.text)
            if node is not token and node.tail:
                node.tail = re.sub(r'\s+', '', node.tail)
    number = text(anchor.find('./span[@class="rail-number"]')).strip()
    return number, text(anchor).strip().removeprefix(number).strip()

def local_section_label(n, lang):
    if lang=='zh':
        digits = '零一二三四五六七八九'
        tens, ones = divmod(n, 10)
        if n>=100:
            return f'{n}、'
        return ((digits[tens] if tens>1 else '')+('十' if tens else '')+
                (digits[ones] if ones else '')+'、')
    label = ''
    for value,token in ((1000,'M'),(900,'CM'),(500,'D'),(400,'CD'),(100,'C'),(90,'XC'),
                        (50,'L'),(40,'XL'),(10,'X'),(9,'IX'),(5,'V'),(4,'IV'),(1,'I')):
        count,n = divmod(n,value)
        label += token*count
    return label+'.'


def check_article_directories(doc, main_content, rel, lang, local, navigation, pages, require,
                              section_targets, unnumbered_pages, canonical_topics, specs):
    layouts = styled(doc, 'doc-layout')
    require(len(layouts)==1,rel+': expected a single article layout')
    if len(layouts)!=1:
        return
    layout = layouts[0]
    chapters = styled(layout, 'chapter-nav')
    outlines = styled(layout, 'page-nav')
    page_number, _ = numbered_link(main_content.find('.//h1'))
    if local == 'index.html':
        require(not page_number, rel+': homepage hero title should have no number')
        section_prefix = '1'
    elif local in unnumbered_pages:
        require(not page_number, rel+': flagship title should have no number')
        crumb = next(iter(styled(main_content, 'breadcrumb')), None)
        require(crumb is not None and not numbered_link(crumb.find('./span[@aria-current="page"]'))[0],
                rel+': flagship breadcrumb should have no number')
        section_prefix = ''
    else:
        require(bool(re.fullmatch(r'[1-9]\d*(?:\.[1-9]\d*){0,2}',page_number)),rel+': article title has no page number')
        section_prefix = page_number
    headings = [h for h in main_content.iter() if h.tag in {'h2','h3','h4','h5','h6'}]
    unnumbered_sections = {'flagships', *(h.get('id') for card in styled(main_content,'gallery-card')
                                         for h in card.findall('./h2'))}
    counters = [0]*7
    for heading in headings:
        level = int(heading.tag[1])
        require(level<=3,rel+': article headings must stop at H3')
        if heading.get('id') in unnumbered_sections:
            require(heading.get('id') and not numbered_link(heading)[0],
                    rel+': flagship heading must have an anchor and no number')
            continue
        counters[level] += 1
        counters[level+1:] = [0]*(6-level)
        if local in ('index.html','reference/index.html'):
            number = '.'.join([section_prefix]+[str(n) for n in counters[2:level+1] if n])
        elif level==2:
            number = local_section_label(counters[level], lang)
        else:
            number = ('（%d）' if lang=='zh' else '(%d)') % counters[level]
        heading_num, heading_title = numbered_link(heading)
        require(heading.get('id') and heading_num==number,
                rel+': heading number or anchor differs at '+str(heading.get('id')))
        require(not re.match(r'^(?:\d+[.、]|[一二三四五六七八九十]+、)\s*', heading_title),
                rel+': double-numbered heading text at '+str(heading.get('id'))+': '+heading_title)
    for fold in main_content.iter('details'):
        name = fold.get('data-example-fold')
        require(specs.get(name, {}).get('fold_code') is True and
                fold.get('class') == 'example-code-fold' and 'open' not in fold.attrib and
                [node.tag for node in fold] == ['summary', 'div'] and
                fold[1].get('id') == 'example-' + name and fold[1].get('data-example-kind') == 'plot',
                rel+': only explicitly designated example code may be folded')
    panels = styled(main_content, 'code-panel')
    require(len(panels)==sum(1 for _ in main_content.iter('pre')),
            rel+': every displayed code or output block needs a copy toolbar')
    for panel in panels:
        require([n.tag for n in panel]==['div','pre'] and panel[0].get('class')=='code-toolbar',
                rel+': code and console output need a static toolbar directly adjoining their contents')
    if local == 'index.html':
        require(not chapters and not outlines, rel+': homepage contains article directories')
        return
    expected_chapters = [group['id'] for group in navigation]
    require(len(chapters)==1, rel+': expected a single chapter directory')
    if len(chapters)!=1:
        return
    tree = chapters[0]
    groups = styled(tree, 'chapter-group')
    require([g.get('data-chapter') for g in groups]==expected_chapters, rel+': missing or reordered site chapters')
    current = [a for a in tree.iter('a') if a.get('aria-current')=='page']
    require(len(current)==1 and target(rel,current[0].get('href',''))==(rel,''),
            rel+': chapter directory must identify this page')
    for nav in [*chapters, *outlines]:
        for node in nav.iter('details'):
            classes = node.get('class', '').split()
            if 'nav-directory-pages' in classes:
                continue
            if 'chapter-children' in classes:
                active = any(a.get('aria-current') == 'page' for a in node.iter('a'))
                # Also open when this chapter owns a standalone landing link (e.g. reference/index.html)
                parent_group = next((g for g in groups if node in list(g)), None)
                if parent_group is not None and any(a.get('aria-current') == 'page' for a in parent_group.iter('a')):
                    active = True
                require(('open' in node.attrib) == active,
                        rel+': chapter drawer must open only for the active top-level module')
            else:
                require('open' in node.attrib,
                        rel+': rail panel and section disclosures must remain open')
        for directory in styled(nav, 'nav-directory', 'li'):
            sub = directory.find('./details')
            active = any(a.get('aria-current') == 'page' for a in directory.iter('a'))
            is_ref_index_group = local == 'reference/index.html' and any(
                '#family-' in (a.get('href') or '') for a in directory.findall('./a')
            )
            require(sub is not None and (('open' in sub.attrib) == (active or is_ref_index_group)),
                    rel+': nested directory submenu must open only when active')
    page_targets = {(lang+'/'+page['canonical_path'],'') for page in pages.values()} | {(rel,'')}
    page_targets.update(section_targets)
    page_targets.update((lang+'/'+topic,'') for topic in canonical_topics)
    api_menu = doc.find('.//ul[@id="site-menu-reference"]')
    if api_menu is not None:
        page_targets |= {target(rel,a.get('href','')) for a in api_menu.iter('a')}
    tree_links = [target(rel,a.get('href','')) for a in tree.iter('a')]
    require(set(tree_links)==page_targets and len(tree_links)==len(page_targets),
            rel+': chapter links differ from the handbook and API directories or repeat entries')

    if current:
        require(numbered_link(current[0])[0]==page_number,rel+': chapter entry and visible H1 disagree')
    require(len(outlines)==int(bool(headings)),rel+': outline must be omitted when there are no article headings')
    if headings and outlines:
        links = list(outlines[0].iter('a'))
        require([a.get('href') for a in links]==['#'+h.get('id') for h in headings] and
                [numbered_link(a) for a in links]==[numbered_link(h) for h in headings],
                rel+': outline must follow all numbered article headings')
    require([node for node in layout if node in chapters+outlines+[main_content]]==chapters+outlines+[main_content],
            rel+': expected chapter directory, page outline and article in reading order')


def check_step_outputs(main, source, lang, rel, specs, output, siblings, require, destination):
    requested = STEP.findall(source)
    ids = [f'{name}:{key}' for name, key in requested]
    visible_ids = [f'{name}:{key}' for name, key in requested if not specs[name].get('figure_only')]
    blocks = [node for node in main.iter() if node.get('data-step') and not node.get('data-step-kind')]
    results = styled(main, 'handbook-step-output', 'figure')
    require([b.get('data-step') for b in blocks] == visible_ids and [r.get('data-step') for r in results] == ids,
            rel + ': displayed checkpoints or output order differ from the article')
    for name in dict.fromkeys(name for name, _ in requested):
        keys = [key for recipe, key in requested if recipe == name]
        require(keys == [k for k in recipe_steps(name) if k in keys],
                rel + ': checkpoints repeat or run out of source order in ' + name)
        require(name in MARKER.findall(source), rel + ': missing complete runnable example for ' + name)
    by_step = {b.get('data-step'): b for b in blocks}
    for (name, key), result in zip(requested, results):
        kind = recipe_steps(name)[key]['kind']
        stem = f'{name}--{key}'
        require(result.get('data-step-kind') == kind, rel + ': wrong result kind for ' + stem)
        if not specs[name].get('figure_only'):
            block = by_step.get(f'{name}:{key}')
            require(block is not None and siblings.get(block) is result and
                    text(block.find('.//pre/code')) == step_source(name, key, lang),
                    rel + ': expected matching code immediately before the result for ' + stem)
        if kind == 'data':
            raw = (output / (stem + '.txt')).read_text().rstrip('\n')
            # The final template wraps pre in the same panel as the other console results.
            console = result.findall('.//pre')
            require(len(console) == 1 and bool(raw) and console_text(text(console[0])) == console_text(raw),
                    rel + ': console output differs from the actual R result for ' + stem)
        else:
            img = result.find('.//img')
            link = result.find('a')
            label = specs[name]['steps'][key][lang]
            target = ('assets/handbook/' + stem + '.png', '')
            png = output / (stem + '.png')
            with png.open('rb') as handle:
                dims = tuple(map(str, struct.unpack('>II', handle.read(24)[16:])))
            require(img is not None and link is not None and destination(rel, img.get('src', '')) == target
                    and destination(rel, link.get('href', '')) == target and img.get('alt') == label
                    and text(result.find('figcaption')).strip() == label and (img.get('width'), img.get('height')) == dims,
                    rel + ': wrong image, caption or dimensions for ' + stem)
    return len(requested)


def target(page, url):
    """Resolve the same relative URL a browser would see on a project Pages site."""
    result = urlsplit(urljoin(BASE+page, url))
    if result.netloc != 'local.invalid' or result.scheme != 'https':
        return None
    path = unquote(result.path)
    if not path.startswith('/ggchord/'):
        raise ValueError(f'{page}: link outside the website: {url}')
    name = path[len('/ggchord/'):]
    return name+('index.html' if path.endswith('/') else ''), unquote(result.fragment)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def clipboard(details):
    code = details.find('.//pre//code')
    if code is None:
        code = details.find('.//pre')
    if code is None:
        raise ValueError('A code panel has no preformatted content')
    lines = styled(code, 'r-in', 'span')
    return '\n'.join(map(text,lines)) if lines else text(code)


def scripts_for_comparison(rows):
    # R's parser discards localized comments and preserves string literals,
    # call arguments, signatures and the order of all executable expressions.
    code = '''
    x <- jsonlite::fromJSON(file("stdin"), simplifyVector=FALSE)
    parse_input <- function(s) parse(text=s, keep.source=FALSE)
    for (id in names(x)) {
      v <- x[[id]]
      if (!identical(parse_input(v[[1]]), parse_input(v[[2]]))) stop(id, ": EN and Han R code differ")
    }'''
    subprocess.run(['Rscript','--vanilla','-e',code], input=json.dumps(rows), text=True, check=True)


def run_redirects(scripts, cases):
    # Exercise the generated redirects themselves, including the historical hash.
    code = """
const {scripts,cases} = JSON.parse(require('fs').readFileSync(0,'utf8'));
const vm = require('vm'), base = 'https://local.invalid/ggchord/';
const compiled = new Map(Object.entries(scripts).map(([name,code])=>[name,new vm.Script(code)]));
for (const [start,end] of cases) {
  let url = new URL(start,base);
  for (let i=0;i<10;i++){
    const name=url.pathname.slice(new URL(base).pathname.length), script=compiled.get(name);
    if(!script) break;
    let next;
    script.runInNewContext({location:{pathname:url.pathname, hash:url.hash, replace:s=>{next=new URL(s,url)}},
        addEventListener:()=>{}, localStorage:{getItem:()=>null}});
    if(!next || next.href===url.href) break;
    url=next;
  }
  if(url.href!==new URL(end,base).href) throw Error(start+' => '+url.href+'; expected '+end);
}"""
    subprocess.run(['node','-e',code],input=json.dumps(dict(scripts=scripts,cases=cases)), text=True,check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--site', type=Path, default=ROOT/'.site')
    parser.add_argument('--reference-only', action='store_true',
                        help='Audit the current bilingual API reference, search and incoming bookmarks in an existing handbook')
    parser.add_argument('--require-install-commit', action='store_true',
                        help='Require a verified source commit for a development site prepared for deployment')
    parser.add_argument('--report', type=Path, help='Write a JSON summary at this path')
    parser.add_argument('--reference-inputs', type=Path, help='Save the actual EN/Han reference clipboard inputs for independent replay')
    args = parser.parse_args()
    site = args.site.resolve()
    if not (site/'build-manifest.json').is_file():
        parser.error(f'{site} has no completed build manifest')
    manifest = read(site/'build-manifest.json')
    if manifest.get('channel') == 'development':
        commit = manifest.get('install_commit')
        if args.require_install_commit and not commit:
            parser.error('A development site prepared for deployment must pin its installation commit')
        if commit:
            metadata = read(site/'build-metadata.json')
            if (not isinstance(commit, str) or not re.fullmatch(r'[0-9a-f]{40}', commit)
                    or manifest.get('dirty') is not False
                    or any(record.get(field) != commit for record in (manifest, metadata)
                           for field in ('source_commit', 'runtime_source_commit', 'install_commit'))
                    or manifest.get('commit') != commit):
                parser.error('Development installation commit disagrees with the verified source')
    registry = read(WEB/'pages.json')
    pages = {p['slug']:p for p in registry if p['kind']!='alias'}
    plasmid_cases = [p['canonical_path'] for p in pages.values() if p.get('parent')=='plasmid-catalog']
    alias_pages = {p['slug']+'.html' for p in registry if p['kind']=='alias'}
    navigation = read(WEB/'navigation.json')
    menu_sections = read(WEB/'manual-sections.json')
    nav_ui = read(WEB/'navigation-ui.json')
    plot_sections = menu_sections['plots']
    flagship_plot_sections = [s for s in plot_sections if s.get('flagships') or s.get('flagship_catalog')]
    def flagship_listing(section):
        keys = list(section.get('flagships', []))
        catalog = section.get('flagship_catalog')
        if catalog:
            return [k for k in keys if pages[k].get('parent')!=catalog] + [catalog]
        return keys

    def flagship_menu_keys(section):
        keys = flagship_listing(section)
        catalog = section.get('flagship_catalog')
        children = [k for k in section['pages'] if catalog and pages[k].get('parent')==catalog and k not in keys]
        return keys + children

    def section_menu_keys(section):
        flagships = flagship_menu_keys(section)
        return [k for k in section['pages'] if k not in flagships] + flagships

    def section_destination(key, lang):
        slug, _, anchor = key.partition('#')
        return (lang+'/'+pages[slug]['canonical_path'], anchor)
    groups = [g for g in navigation if g.get('navbar')]
    specs = read(WEB/'handbook-examples.json')
    home = read(WEB/'home.json')
    previews = {row['id']:row for row in read(WEB/'home-previews.json')}
    full_cases = {row['id']:row['page'] for row in read(WEB/'manual-figures.json')}
    example_cases = {p['canonical_path']:MARKER.findall((WEB/'en'/(p['slug']+'.md')).read_text())
                     for p in pages.values() if p['canonical_path'] in {full_cases[row['full']] for row in previews.values()}}
    flex = read(WEB/'flexible-parameters.json')
    parameters = read(site/'parameter-directory.json')
    formals = {(r['api'],r['parameter']):r for r in parameters}
    manual = read(WEB/'reference-manual/structure.json')
    api = manual['topics']
    shared_articles = manual['articles']
    locales = {lang: read(WEB/'reference-manual'/f'{lang}.json') for lang in LANGUAGES}
    families = read(WEB/'reference-manual/families.json')
    api_manifest = read(site/'api-reference-manifest.json')
    owner = {topic: head for head, members in families.items() for topic in members}

    def api_path(topic):
        return 'reference/'+owner[topic]+'.html'

    def bookmark(topic, old=''):
        if not old or old in ('api-'+topic, 'main'):
            return 'api-'+topic
        return old if topic==owner[topic] else topic+'-'+old

    moved_bookmarks = {}
    for lang in LANGUAGES:
        for head, members in manual['previous_family_members'].items():
            source = lang+'/reference/'+head+'.html'
            moves = moved_bookmarks[source] = {}
            for topic in members:
                dest = lang+'/'+api_path(topic)
                moves['api-'+topic] = (dest,bookmark(topic))
                parts = {'purpose','description','usage','value','details','examples','related'}
                if api[topic]['arguments']:
                    parts.add('arguments')
                if api[topic]['roles'] or owner[topic] in shared_articles:
                    parts.add('roles')
                if locales[lang]['topics'][topic]['errors'] or owner[topic] in shared_articles:
                    parts.add('errors')
                keys = api[topic]['defaults']
                anchors = {'ref-'+p for p in parts} | {'arg-'+k for k in keys if k!='...'}
                anchors.update(formals[topic,k]['anchor'] for k in keys)
                moves.update({topic+'-'+anchor: (dest, bookmark(topic, anchor)) for anchor in anchors})
    rd = {p.stem:re.findall(r'\\alias\{([^}]+)\}',p.read_text()) for p in (ROOT/'man').glob('*.Rd')}
    exports = set(re.findall(r'^export\(([^)]+)\)',(ROOT/'NAMESPACE').read_text(),re.M))
    canonical_scripts = prepare_examples(manual)
    rendered = read(site/'assets/handbook/rendered.json')
    output = read(site/'reference-output.json')
    output_rows = output['topics']
    migrations = read(WEB/'page-migrations.json')
    for lang in LANGUAGES:
        for head, members in manual.get('retired_family_members', {}).items():
            source = lang+'/reference/'+head+'.html'
            moves = moved_bookmarks.setdefault(source, {})
            for topic in members:
                mapping = migrations[f'reference/{topic}.html']
                moves['api-'+topic] = target(lang+'/index.html', mapping[''])
                moves['example-'+topic] = target(lang+'/index.html', mapping['ref-examples'])
                moves.update({f'{topic}-{anchor}': target(lang+'/index.html', dest)
                              for anchor, dest in mapping.items() if anchor})
    retired_api = {path for path in migrations if path.startswith('reference/')}
    routes = read(site/'legacy-routes.json')
    retired = set(read(site/'retired-routes.json'))
    identifiers, scripts, references, signatures = {}, {}, {}, {}
    links, cases, errors = set(), set(), []
    handbook_inputs = 0
    counts = Counter()
    figures = {}
    argument_terms = {}
    body_anchors = {}
    expected_pages = {p['canonical_path'] for p in pages.values()}
    canonical_topics = {'reference/'+slug+'.html' for slug in families}
    aliases = {'reference/'+topic+'.html':topic for topic,head in owner.items() if topic!=head}
    reference_urls = {api_path(topic)+'#api-'+topic for topic in owner}
    reference_pages = canonical_topics | {'reference/index.html'}

    def stylesheets(doc, rel):
        return [target(rel, node.get('href','')) for node in doc.iter('link')
                if 'stylesheet' in node.get('rel','').split()]

    theme_styles = {}
    for lang in LANGUAGES:
        rel = lang+'/parameters.html'
        theme_styles[lang] = stylesheets(Document(site/rel).root,rel)
    expected_pages.update(canonical_topics)
    expected_pages.update(('authors.html','LICENSE.html','LICENSE-text.html','404.html'))

    def require(ok, message):
        if not ok:
            errors.append(message)

    expected_cases = [pages[k]['canonical_path'] for s in flagship_plot_sections for k in s['flagships']]
    require(len(expected_cases)==len(set(expected_cases)) and
            set(expected_cases)=={full_cases[p['full']] for p in previews.values()},
            'The plotting guide and home page must feature the same flagship figures once each')
    flagship_keys = {k for s in flagship_plot_sections for k in flagship_menu_keys(s)}
    unnumbered_pages = {pages[k]['canonical_path'] for k in flagship_keys}
    flagship_headings = {lang:{} for lang in LANGUAGES}
    for lang in LANGUAGES:
        for section in flagship_plot_sections:
            dest = section_destination(section['pages'][0]+'#flagships',lang)
            page = Document(site/dest[0]).root
            heading = numbered_link(page.find('.//main//h2[@id="flagships"]'))
            require(heading==('',nav_ui['flagships'][lang]),dest[0]+': expected an unnumbered flagship heading')
            flagship_headings[lang][dest] = heading

    def destination(page, url):
        try:
            return target(page,url)
        except ValueError as error:
            errors.append(str(error))
            return None

    def remember(page, url):
        pair = destination(page,url)
        if pair:
            links.add((page,url,*pair))
        return pair

    require(set(owner)==set(api) and sum(map(len,families.values()))==len(owner)
            and all(members and members[0]==head for head,members in families.items()),
            'Reference families must partition the API and start with their canonical function')
    require(api_manifest.get('families')==families and set(api_manifest['topics'])==set(api)==
            exports | {'facet_null','facet_grid','facet_wrap'}, 'Published reference differs from source API families')
    require(api_manifest.get('shared_articles')==list(shared_articles), 'Published shared articles differ from source')
    require(set(formals)=={(name,arg) for name,info in api.items() for arg in info['defaults']},
            'Parameter directory does not match documented arguments')
    require(len(formals)==len(parameters) and all(r['api'] == r['topic'] and r['api'] in api for r in parameters),
            'Parameter directory names a duplicate or unknown exported argument')
    active_flexible = {name: fields for name, fields in flex.items()
                       if not args.reference_only or name in api}
    require(all((api,arg) in formals for api,args_here in active_flexible.items() for arg in args_here),
            'Flexible argument missing from the runtime parameter directory')
    plots = {key for key,s in specs.items() if s['kind']=='plot'}
    png_dimensions = {}
    if not args.reference_only:
        observed = read(site / 'assets/handbook/step-outputs.json')
        provenance = step_provenance()
        for lang in LANGUAGES:
            used = {f'{name}:{key}' for page in pages.values()
                    for name, key in STEP.findall((WEB / lang / (page['slug'] + '.md')).read_text())}
            require(used == set(provenance), lang + ': missing or unknown intermediate examples')
        require(set(observed) == set(provenance), 'Rendered checkpoint inventory differs from the teaching scripts')
        for step_id, record in provenance.items():
            artifact = site / 'assets/handbook' / record['file']
            require(artifact.is_file() and observed.get(step_id) == dict(record, output_sha256=digest(artifact)),
                    step_id + ': result or cumulative source digest differs from the render manifest')
        require(set(rendered)==plots, 'Rendered plot inventory differs from registered plotting scripts')
        for name in sorted(plots):
            png = site/'assets/handbook'/(name+'.png')
            script = (displayed_source(name, 'en') + '\n').encode()
            record = rendered.get(name,{})
            require(png.is_file() and record.get('png_sha256')==digest(png), name+': wrong rendered PNG digest')
            require(record.get('source_sha256')==hashlib.sha256(script).hexdigest(), name+': plotted script differs from source')
            if png.is_file():
                with png.open('rb') as handle:
                    header = handle.read(24)
                if len(header)==24:
                    png_dimensions[name] = tuple(map(str,struct.unpack('>II', header[16:24])))
                dims = tuple(round(specs[name][d]*specs[name].get('dpi',144)) for d in ('width','height'))
                require(len(header)==24 and header[:8]==b'\x89PNG\r\n\x1a\n' and
                        all(abs(x-y)<=1 for x,y in zip(struct.unpack('>II', header[16:24]), dims)),
                        name+': PNG format/dimensions differ from plotting manifest')
    require(set(output_rows) == set(api), 'Reference output inventory differs from the published topics')
    require(output.get('status')=='passed', 'Native render reported failed example output')
    if not args.reference_only:
        for name in ('website-data-sources.tsv', 'flagship-data-sources.tsv'):
            served = site/'assets'/name
            require(served.is_file() and digest(served)==digest(ROOT/'data-raw'/name),
                    'Case data source differs from its original: '+name)
        for name in ('examples.json', 'examples', 'ggchord-source.zip'):
            require(not (site/'assets'/name).exists(), 'Retired public download is still present: '+name)
        require(not list((site/'assets').rglob('*.R')), 'Example or package scripts still published under assets/')
    primary = ['index']+[g['landing'] for g in groups if g['landing']!='index']
    expected_nav = [pages[k]['canonical_path'] for k in primary]
    menus = {lang: {} for lang in LANGUAGES}
    chapter_labels = {group['id']:str(i) for i,group in enumerate(navigation,1)}
    for group in groups:
        landing = group['landing']
        keys = [landing, *group['pages']]
        for child in navigation:
            if child.get('parent')==group['id']:
                keys.extend([child['landing'],*child['pages']])
        keys = list(dict.fromkeys(keys))
        if group['id']=='plots':
            ordered = [k for section in plot_sections for k in section_menu_keys(section)]
            keys = [landing, *[k for k in ordered if k!=landing]]
        for lang in LANGUAGES:
            path = lang+'/'+pages[landing]['canonical_path']
            doc = Document(site/path).root
            menu = []
            labels = {target(path,a.get('href','')):numbered_link(a)
                      for tree in styled(doc,'chapter-nav') for a in tree.iter('a')}
            for key in keys:
                dest = section_destination(key, lang)
                number, label = labels.get(dest,('',''))
                require(bool(label) and bool(number)==(key not in flagship_keys),
                        path+': incorrect chapter title or number for '+key)
                menu.append((dest,number,label))
            if len(keys)==1:
                for outline in styled(doc,'page-nav'):
                    for a in outline.iter('a'):
                        menu.append((target(path,a.get('href','')),*numbered_link(a)))
            if len(menu)>1:
                menus[lang]['site-menu-'+group['id']] = menu
    for path in sorted(site.rglob('*.html')):
        rel = path.relative_to(site).as_posix()
        parts = rel.split('/',1)
        lang, local = parts if len(parts)==2 and parts[0] in LANGUAGES else (None, rel)
        doc = Document(path).root
        all_ids = [n.get('id') for n in doc.iter() if n.get('id')]
        identifiers[rel] = set(all_ids)
        if args.reference_only and not local.startswith('reference/'):
            # The reference-only build preserves the retained handbook.
            # Incoming links from those pages belong to the full site audit.
            continue
        require(len(all_ids)==len(set(all_ids)),rel+': duplicate IDs')
        require(not any('download' in node.attrib or 'example-download' in node.get('class','').split()
                        for node in doc.iter()), rel+': a download control remains')
        require(not any(pre.find('.//a') is not None for pre in doc.iter('pre')), rel+': code contains a link')
        for node in doc.iter():
            for attr in ('href','src','data-code-url','data-search'):
                if node.get(attr):
                    remember(rel, node.get(attr))
            if node.get('srcset'):
                for item in node.get('srcset').split(','):
                    remember(rel,item.strip().split()[0])
            if node.tag=='img':
                require('alt' in node.attrib, rel+': image lacks an alt attribute')
        if lang:
            require(doc.find('.//html').get('lang')==('en' if lang=='en' else 'zh-Hans'),rel+': incorrect document language')
        main_content = doc.find('.//main')
        if rel in routes or rel in retired or local in aliases or (not lang and local.startswith('reference/')) or (lang and local in migrations):
            inline = [text(n) for n in doc.iter('script') if 'location.replace' in text(n)]
            if inline:
                scripts[rel] = '\n'.join(inline)
        if rel in moved_bookmarks:
            handoff = [text(n) for n in doc.iter('script') if 'data-reference-bookmarks' in n.attrib]
            require(len(handoff)==1,rel+': missing bookmark handoff for former family members')
            if handoff:
                scripts[rel] = handoff[0]
        if lang and local in alias_pages:
            require(rel in scripts and not styled(doc,'code-panel') and not styled(doc,'site-primary-nav'),
                    rel+': historical article must be a redirect')
        if not lang or local not in expected_pages:
            continue
        require(main_content is not None,rel+': expected a canonical page, found a redirect or incomplete document')
        if main_content is None:
            continue
        if local in reference_pages:
            require(stylesheets(doc,rel)==theme_styles[lang],rel+': API article does not use the handbook stylesheets')
        main_ids = {n.get('id') for n in main_content.iter() if n.get('id')}
        check_article_directories(doc,main_content,rel,lang,local,navigation,pages,require,
                                  flagship_headings[lang],unnumbered_pages,canonical_topics,specs)
        scope = [s for s in flagship_plot_sections if local in ('installation.html', pages[s['pages'][0]]['canonical_path'])]
        if scope:
            require('flagships' in main_ids, rel+': missing flagship figures section')
            listings = main_content.findall('.//div[@data-flagship-module]')
            require([n.get('data-flagship-module') for n in listings]==[s['pages'][0] for s in scope],
                    rel+': flagship figures differ from the module directory')
            for listing, section in zip(listings,scope):
                expected = [(lang+'/'+pages[k]['canonical_path'],'') for k in flagship_listing(section)]
                require([destination(rel,a.get('href','')) for a in listing.iter('a')]==expected,
                        rel+': incorrect flagship links on module overview')
        trees = styled(doc, 'chapter-nav') + styled(doc, 'site-primary-nav')
        for tree in trees:
            groups_here = styled(tree, 'flagship-links')
            require(len(groups_here)==len(flagship_plot_sections), rel+': missing flagship navigation group')
            for node, section in zip(groups_here, flagship_plot_sections):
                expected = [(lang+'/'+pages[k]['canonical_path'],'') for k in flagship_menu_keys(section)]
                dest = section_destination(section['pages'][0]+'#flagships',lang)
                is_menu = 'site-primary-nav' in tree.get('class','').split()
                tag = 'span' if is_menu else 'a'
                heading = node.find(f'./{tag}[@class="flagship-nav-title"]')
                number, title = flagship_headings[lang][dest]
                require(node.get('aria-label')==nav_ui['flagships'][lang] and
                        heading is not None and (is_menu or destination(rel,heading.get('href',''))==dest) and
                        numbered_link(heading)==(number,title) and
                        all(not numbered_link(a)[0] for a in node.findall('./ul//a')) and
                        [destination(rel,a.get('href','')) for a in node.findall('./ul//a')]==expected,
                        rel+': incorrect flagship navigation for '+section['pages'][0])
                catalog = section.get('flagship_catalog')
                if catalog:
                    wrappers = styled(node,'nav-directory','li')
                    require(len(wrappers)==1 and
                            destination(rel,wrappers[0].find('a').get('href',''))==(lang+'/'+pages[catalog]['canonical_path'],'') and
                            [destination(rel,a.get('href','')) for a in wrappers[0].findall('./details/ul/li/a')]==
                            [(lang+'/'+path,'') for path in plasmid_cases],
                            rel+': the plasmid directory must own all thirteen cases once')
        body_anchors[rel] = main_ids
        require({'main','site-search','site-language'} <= identifiers[rel], rel+': missing accessibility, search or language entry')
        nav = styled(doc,'site-primary-nav')
        targets = [destination(rel,a.get('href','')) for a in styled(nav[0],'nav-link','a')] if nav else []
        require(targets==[(lang+'/'+n,'') for n in expected_nav],rel+': incorrect primary navigation')
        primary_numbers = [numbered_link(a)[0] for a in styled(nav[0],'nav-link','a')] if nav else []
        require(primary_numbers==[chapter_labels['home'],*[chapter_labels[g['id']] for g in groups]],
                rel+': primary chapter numbers differ from the registry')
        actual_menus = {n.get('id'):[(destination(rel,a.get('href','')),*numbered_link(a)) for a in n.iter('a')]
                        for n in styled(doc,'site-nav-menu')}
        require(actual_menus==menus[lang],rel+': dropdown destinations, numbers or titles differ from the directories')
        for menu in styled(doc, 'site-nav-menu'):
            group_id = menu.get('id').removeprefix('site-menu-')
            sections = menu_sections.get(group_id, [])
            landing = next(g['landing'] for g in groups if g['id']==group_id)
            sections = [s for s in sections if any(key!=landing for key in s['pages'])]
            columns = styled(menu, 'menu-group', 'li')
            if not sections:
                flat = [k for k in next(g['pages'] for g in groups if g['id']==group_id) if k!=landing]
                require(len(columns)==int(bool(flat)), rel+': incorrect flat menu group count for '+group_id)
                if flat:
                    require([destination(rel,a.get('href','')) for a in columns[0].iter('a')]==[section_destination(k,lang) for k in flat],
                            rel+': incorrect flat menu entries for '+group_id)
                continue
            require(len(columns)==len(sections), rel+': incorrect menu group count for '+group_id)
            for column, section in zip(columns, sections):
                expected = [section_destination(k,lang) for k in section_menu_keys(section) if k!=landing]
                require('menu-group' in column.get('class','').split() and
                        numbered_link(column.find('./span')) == (f"{chapter_labels[group_id]}.{sections.index(section)+2}", section['title'][lang]) and
                        [destination(rel,a.get('href','')) for a in column.iter('a')]==expected,
                        rel+': incorrect menu column '+section['title'][lang])
        utilities = styled(doc,'site-nav-tools')
        controls = utilities[0].findall('./li') if utilities else []
        require(len(controls)==4, rel+': incorrect toolbar control count')
        if len(controls)==4:
            search = controls[0].find('.//input[@id="site-search"][@type="search"][@aria-controls="site-results"]')
            github = controls[1].find('./a[@aria-label="GitHub"][@href]')
            appearance = controls[2].find('./button[@id="dropdown-lightswitch"][@aria-labelledby="appearance-label"]')
            language = controls[3].find('./details/summary')
            require(all(control is not None and control.get('tabindex') is None for control in
                        (search, github, appearance, language)), rel+': toolbar order or native focus is incorrect')
            require(search is not None and search.get('placeholder')==nav_ui['search_hint'][lang] and
                    text(controls[0].find('.//label[@for="site-search"]'))==nav_ui['search'][lang] and
                    controls[0].find('.//ul[@id="site-results"][@role="listbox"]') is not None,
                    rel+': inline search is incorrect')
            require(appearance is not None and text(appearance.find('./span[@id="appearance-label"]'))==nav_ui['appearance'][lang],
                    rel+': appearance label is incorrect')
            require(text(language).strip()=='🌐 '+nav_ui['language'][lang], rel+': visible language label is incorrect')
        other = 'zh' if lang=='en' else 'en'
        switch = doc.find('.//a[@id="site-language"]')
        require(switch is not None and destination(rel,switch.get('href',''))==(other+'/'+local,''),
                rel+': language switch does not lead to corresponding page')
        toggles = styled(doc,'site-nav-toggle','button')
        require({t.get('aria-controls') for t in toggles}==set(menus[lang]),rel+': missing menu control')
        for toggle in toggles:
            require(toggle.get('aria-controls') in identifiers[rel] and toggle.get('aria-expanded')=='false',
                    rel+': menu button has no matching controlled menu')
        if local == 'data.html':
            definitions = styled(main_content, 'field-definitions', 'div')
            table_source = (WEB/lang/'data.md').read_text()
            require(len(definitions)==table_source.count('class="field-definitions"') and len(definitions)>=5 and all(
                'table-scroll' in block.get('class','').split() and
                len(block.findall('./table/thead/tr/th'))==3 for block in definitions),
                rel+': incomplete field-definition tables')
            require(len(list(main_content.iter('table')))>len(definitions) and
                    main_content.find('.//table/colgroup/col[@style]') is None,
                    rel+': data records or field descriptions still have inferred column widths')
        for table in main_content.iter('table'):
            rows = table.findall('./tbody/tr')
            if not rows:
                continue
            numeric_columns = 0
            for i in range(max(map(len,rows))):
                cells = [row[i] for row in rows if len(row)>i]
                values = [text(cell).strip() for cell in cells if text(cell).strip() not in {'','NA','N/A','—'}]
                headers = [r[i] for r in table.findall('./thead/tr') if len(r)>i]
                identifier = any(re.search(r'(^|[^a-z])(id|identifier|[qs]?accver)([^a-z]|$)|标识',
                                           text(h).lower()) for h in headers)
                numeric = not identifier and bool(values) and all(re.fullmatch(
                    r'[+−-]?(?:(?:\d{1,3}(?:,\d{3})+|\d+)(?:\.\d+)?|\.\d+)(?:[eE][+-]?\d+)?%?',v) for v in values)
                expected_alignment = 'numeric' if numeric else 'text-cell'
                numeric_columns += int(numeric)
                require(all(h.get('scope')=='col' for h in headers if h.tag=='th'),
                        f'{rel}: column {i+1} has a header without a column scope')
                require(all(expected_alignment in c.get('class','').split() and
                            'text-align' not in c.get('style','') and c.get('align') is None for c in cells+headers),
                        f'{rel}: inconsistent table alignment in column {i+1}')
            require(('record-table' in table.get('class','').split())==bool(numeric_columns),
                    rel+': record-table alignment does not match its columns')
        if local in canonical_topics:
            members = families[path.stem]
            shared = path.stem in shared_articles
            entry_attr = 'data-api-signature' if shared else 'data-api'
            entries = {node.get(entry_attr):node for node in main_content.iter() if node.get(entry_attr)}
            require(list(entries)==members,rel+': functions differ from their family or appear out of order')
            defaults = {}
            for dl in styled(main_content,'reference-arguments','dl'):
                for term,definition in zip(dl.findall('dt'),dl.findall('dd')):
                    keys = {text(node) for node in styled(term,'argument-anchor','code')}
                    descriptions = {
                        line: block for block in styled(definition,'argument-description')
                        for line in styled(block,'argument-contract','span')
                    }
                    for line in styled(definition,'argument-contract','span'):
                        for name in line.get('data-functions','').split():
                            for key in line.get('data-parameters','').split():
                                require(key in keys and (name,key) not in defaults,rel+': misplaced parameter contract for '+key)
                                value = api.get(name,{}).get('defaults',{}).get(key)
                                matching = [row for keys_here, row in zip(api[name]['arguments'],
                                            locales[lang]['topics'][name]['arguments']) if key in keys_here]
                                require(value is not None and line.get('data-default') == value and len(matching) == 1
                                        and line.get('data-format') == matching[0]['format'],
                                        rel+': missing input form or incorrect default for '+name+' '+key)
                                if key != '...':
                                    in_prose = len(matching) == 1 and 'default' in matching[0].get('in_prose', [])
                                    printed = text(descriptions[line]) if in_prose and line in descriptions else text(line)
                                    printed_default = value or ('无默认值' if lang=='zh' else 'No default')
                                    require(printed_default in printed, rel+': default missing from the readable text for '+name+' '+key)
                                defaults[name,key] = value
                    require(bool(styled(definition, 'argument-description')) and
                            not styled(definition, 'reference-member-names'),
                            rel+': argument explanations must run beside their member names')
                    if path.stem == 'geom_residue' and keys & {'mapping','data','representation','overflow'}:
                        require(len(styled(definition,'argument-description')) == 1,
                                rel+': the residue argument must have one shared explanation')
                        if keys & {'mapping','data'}:
                            require(not styled(definition,'argument-spec'),
                                    rel+': mappings and cell data repeat a type/default already explained in prose')
            require(set(defaults)=={(name,key) for name in members for key in api[name]['defaults']},
                    rel+': incomplete per-parameter contract lookup')
            scope = main_content
            if shared:
                articles = main_content.findall(f'.//div[@data-api-article="{path.stem}"]')
                require(len(articles)==1 and not main_content.findall('.//section[@data-api]'),
                        rel+': expected a single article with a common reading order')
                if not articles:
                    continue
                scope = articles[0]
                headings = [h.get('id') for h in scope.findall('./section/h2')]
                order = ['ref-usage','ref-arguments','ref-roles','ref-value','ref-details','ref-examples','ref-related']
                require(headings==[id_ for id_ in order if id_ in headings] and
                        {'ref-usage','ref-value','ref-details','ref-examples'} <= set(headings),
                        rel+': incorrect shared API sections')
                usage = scope.findall('./section[@aria-labelledby="ref-usage"]/div[@data-code-kind="signature"]/pre/code')
                signature_nodes = usage[0].findall('./span[@data-api-signature]') if len(usage)==1 else []
                require([node.get('data-api-signature') for node in signature_nodes]==members,
                        rel+': signatures must appear in one usage block')
                examples = scope.find('./section[@aria-labelledby="ref-examples"]')
                featured = shared_articles[path.stem]['featured_examples']
                order = [*featured, *(name for name in members if name not in featured)]
                sections_here = examples.findall('./section') if examples is not None else []
                visible = [node.find('h3').get('id') for node in sections_here if node.find('h3') is not None]
                require(visible==['example-'+name if name==path.stem else bookmark(name,'ref-examples')
                                 for name in order], rel+': every member example needs a visible heading')
                for topic, node in zip(order, sections_here):
                    require(node.find('p') is not None and node.find('./div[@class="reference-example"]') is not None,
                            rel+': every example needs a visible purpose, code and output for '+topic)
                behavior = scope.find('./section[@aria-labelledby="ref-details"]')
                require(behavior is not None and not list(behavior.iter('details')) and
                        {name+'-ref-details' for name in members} <=
                        {n.get('id') for n in behavior.iter()},
                        rel+': member rules must be visible and directly addressable')
                terms = styled(scope,'argument-term')
                expected_terms = list(dict.fromkeys(key for name in members for key in api[name]['defaults']))
                require([text(term.find('code')) for term in terms]==expected_terms,
                        rel+': shared arguments must appear once in signature order')
                shared_badges = set()
                for topic in members:
                    shared_badges.update(flex.get(topic,{}).items())
                require(len(styled(scope,'flexible-parameter'))==len(shared_badges), rel+': stray shared flexible badge')
            for topic in members:
                if topic not in entries:
                    continue
                entry = entries[topic]
                sections = {heading.get('id'):node for node in (scope if shared else entry).iter()
                            for heading in node if heading.tag in ('h2','h3','h4') and heading.get('id')}
                parts = {'purpose','usage','value','details','examples','related'}
                if api[topic]['arguments']:
                    parts.add('arguments')
                if api[topic]['roles']:
                    parts.add('roles')
                require({bookmark(topic,'ref-'+part) for part in parts} <= (main_ids if shared else sections.keys()),
                        f'{rel}#{topic}: missing API documentation section')
                legacy = {'ref-description', *('arg-'+key for key in api[topic]['defaults'] if key!='...')}
                require({bookmark(topic,id_) for id_ in legacy} <= main_ids,
                        f'{rel}#{topic}: missing former description or argument bookmark')
                example_id = 'example-'+topic if shared and topic==path.stem else bookmark(topic,'ref-examples')
                example = sections.get(example_id)
                require(example is not None, f'{rel}#{topic}: missing example section')
                if example is None:
                    continue
                wrapper = example.find('.//div[@class="reference-example"]')
                require(wrapper is not None and wrapper.get('id')=='source-'+topic, rel+': missing example code group')
                if wrapper is None:
                    continue
                row = output_rows[topic]
                source = localize_r(canonical_scripts[topic], lang)
                source_lines = source.splitlines(keepends=True)
                steps = row['steps']
                nodes = list(wrapper)
                expected_order = []
                blocks = [node for node in nodes if node.get('data-code-kind')=='r']
                require(len(blocks)==len(steps), rel+': missing executable step for '+topic)
                copied = ''.join(clipboard(node) for node in blocks)
                require(copied==source, rel+': complete copy differs from the reviewed source for '+topic)
                references[(lang,topic)] = copied
                cues = locales[lang]['topics'][topic].get('example_steps', [])
                require(not cues or len(cues) == len(steps), rel+': walkthrough no longer matches '+topic)
                for index, step in enumerate(steps):
                    if index < len(cues):
                        expected_order.append(('intro', cues[index]))
                    snippet = ''.join(source_lines[step['from']-1:step['to']])
                    expected_order.append(('code', snippet))
                    if step['console']:
                        expected_order.append(('console', console_text(step['console'])))
                    expected_order.extend(('plot','../../assets/reference-examples/'+f) for f in step['figures'])
                actual_order = []
                for node in nodes:
                    if 'example-step-intro' in node.get('class','').split():
                        actual_order.append(('intro', text(node).strip()))
                    elif node.get('data-code-kind')=='r':
                        actual_order.append(('code', clipboard(node)))
                    elif 'data-output' in node.get('class','').split():
                        actual_order.append(('console', console_text(text(node.find('.//pre/code')))))
                    else:
                        link = node.find('a')
                        img = node.find('.//img')
                        src = img.get('src') if img is not None else ''
                        require(link is not None and link.get('href')==src and link.get('data-code-url')=='#source-'+topic,
                                rel+': missing link to full-size API plot for '+topic)
                        actual_order.append(('plot', src))
                require(actual_order == expected_order, rel+': outputs differ from the expressions that produced them in '+topic)
                if args.reference_inputs:
                    folder = args.reference_inputs/lang
                    folder.mkdir(parents=True, exist_ok=True)
                    (folder/(topic+'.R')).write_text(copied)
                sigs = ([text(entry)] if shared else
                        [clipboard(b) for b in styled(entry,'code-panel','div') if b.get('data-code-kind')=='signature'])
                signatures[(lang,topic)] = sigs
                callable_name = api[topic]['usage'].split('(',1)[0]
                args_shown = ['  '+key+(' = '+value if value else '') for key,value in api[topic]['defaults'].items()]
                expected_signature = callable_name+'('+('\n'+',\n'.join(args_shown)+'\n' if args_shown else '')+')'
                require(sigs==[expected_signature],f'{rel}#{topic}: displayed signature differs from API defaults')
                imgs = [n.get('src') for n in example.iter('img')]
                figures[(lang,topic)] = imgs
                marked = set()
                flexible_urls = {
                    'sequence':'../parameters.html#scalar', 'axis':'layout_dotplot.html#ref-details',
                    'strand':'../parameters.html#width', 'strand-offset':'../parameters.html#strand',
                    'fixed-label':'../parameters.html#scope', 'band':'../parameters.html#scope',
                    'position':'position_offset.html#ref-details',
                }
                label = '【支持灵活参数】' if lang=='zh' else '[Flexible parameter]'
                for term in (scope if shared else entry).iter('dt'):
                    for name in styled(term,'argument-term'):
                        code = name.find('code')
                        arg = text(code)
                        if arg not in api[topic]['defaults']:
                            continue
                        ids = {node.get('id') for node in name.iter() if node.get('id')}
                        argument_terms[(lang,topic,arg)] = ids
                        badges = styled(name,'flexible-parameter','a')
                        kind = flex.get(topic,{}).get(arg)
                        if shared:
                            badges = [badge for badge in badges if badge.get('data-flexible-kind')==kind]
                        require(len(badges)==int(bool(kind)), f'{rel}: badge count for {arg}')
                        if badges and kind:
                            marked.add(arg)
                            badge = badges[0]
                            require((shared or list(name)[-2:]==[code,badge]) and text(badge)==label and
                                    badge.get('href')==flexible_urls[kind],
                                    f'{rel}: wrong inline label or destination for {arg}')
                if not shared:
                    require(len(styled(entry,'flexible-parameter'))==len(marked),rel+': stray flexible badge')
                require(marked==set(flex.get(topic,{})),f'{rel}: incorrect flexible parameter badges {marked}')
                require('api-'+topic in main_ids,rel+': missing function heading '+topic)
                if lang=='zh' and not shared:
                    require(bool(re.search('[\u3400-\u9fff]',text(sections.get(bookmark(topic,'ref-purpose'))))),
                            f'{rel}#{topic}: missing Han description')
                if not api[topic]['native']:
                    require(bool(re.search(rf'(?<![A-Za-z0-9_.]){re.escape(topic)}(?![A-Za-z0-9_.])', copied)),
                            f'{rel}#{topic}: rendered example never calls or references {topic}()')
            family_codes = {}
            for topic in members:
                if (lang, topic) not in references:
                    continue
                norm_code = re.sub(r'\s+', ' ', references[(lang, topic)]).strip()
                if norm_code in family_codes:
                    require(False, f'{rel}: duplicate rendered example code between {family_codes[norm_code]} and {topic}')
                family_codes[norm_code] = topic
            continue
        page = next((p for p in pages.values() if p['canonical_path']==local),None)
        if page is None:
            continue
        slug = page['slug']
        heading = ' '.join(numbered_link(main_content.find('.//h1'))[1].split())
        expected_title = home['hero']['title'][lang] if slug=='index' else page['title'][lang]
        require(heading==expected_title,rel+': H1 differs from the registered title: '+heading)
        if slug=='reference':
            groups_here = styled(main_content,'reference-group')
            require(len(groups_here)==len(manual['groups']), rel+': missing reference index category')
            for group, (key, spec) in zip(groups_here,manual['groups'].items()):
                family_heads = list(dict.fromkeys(owner[name] for name in spec['topics']))
                sections = styled(group, 'reference-section')
                require([part.get('aria-labelledby') for part in sections] ==
                        ['index-'+key+'-'+slug for slug in spec.get('sections', {})],
                        rel+': incorrect index subsections for '+key)
                rows = group.findall('.//dl/div')
                family_rows = [row for row in rows if 'reference-shortcuts' not in row.get('class','').split()]
                shortcuts_rows = [row for row in rows if 'reference-shortcuts' in row.get('class','').split()]
                require(all('reference-index-row' in row.get('class','').split() and
                            [child.tag for child in row]==['dt','dd'] for row in rows),
                        rel+': index titles and links must stay in one row')
                for row in rows:
                    links_to_wrap = row.findall('./dd/a')
                    require(all((item.tail or '').isspace() for item in links_to_wrap[:-1]),
                            rel+': adjacent function links must be separated by whitespace')
                require(group.find(f'./h2[@id="family-{key}"]') is not None and
                        len(family_rows)==len(family_heads),rel+': incorrect API families for '+key)
                for head, row in zip(family_heads,family_rows):
                    term, definition = row.find('dt'), row.find('dd')
                    links_to = [destination(rel,a.get('href','')) for a in term.iter('a')]
                    members = [destination(rel,a.get('href','')) for a in definition.iter('a')]
                    family_path = lang+'/'+api_path(head)
                    group_number = numbered_link(group.find('./h2'))[0]
                    require(numbered_link(term.find('a'))[0]==f'{group_number}.{family_heads.index(head)+1}',
                            rel+': incorrect API family number for '+head)
                    require(links_to==[(family_path,'')] and
                            members==[(family_path,bookmark(name)) for name in families[head]],
                            rel+': reference index links do not match the '+head+' family')
                require(len(shortcuts_rows)==int(bool(spec.get('shortcuts'))),
                        rel+': shortcuts must have one labelled index row')
                shortcuts = [a for row in shortcuts_rows for a in row.findall('./dd/a')]
                require([destination(rel,a.get('href','')) for a in shortcuts]==
                        [(lang+'/'+api_path(name), bookmark(name)) for name in spec.get('shortcuts',[])],
                        rel+': wrong shortcuts to functions documented in another category')
            require('reference-filter' in identifiers[rel],rel+': no reference filter')
            require(not re.search(r'Input tables|Shared example data|输入表|共用示例数据',
                                  ' '.join(text(g.find('./h2')) for g in groups_here), re.I),
                    rel+': removed reference groups are present')
        source = (WEB/lang/(slug+'.md')).read_text()
        expected = MARKER.findall(source)
        if local=='plasmid-catalog.html':
            entries = [destination(rel,a.get('href','')) for table in main_content.iter('table') for a in table.iter('a')]
            require(len(plasmid_cases)==13 and not expected and
                    entries==[(lang+'/'+path,'') for path in plasmid_cases],
                    rel+': the case directory must link to each of the thirteen plasmids once')
        if local in plasmid_cases:
            require(len(expected)==1 and specs[expected[0]]['kind']=='plot',
                    rel+': expected one complete plasmid plot')
        previews_here = PREVIEW.findall(source)
        visual_previews = styled(main_content,'handbook-preview','figure')
        preview_images = [destination(rel,img.get('src','')) for fig in visual_previews for img in fig.iter('img')]
        require(preview_images==[('assets/handbook/'+name+'.png','') for name in previews_here],
                rel+': introductory figures differ from their registered examples')
        for name,figure in zip(previews_here,visual_previews):
            spec = specs[name]
            caption = spec['caption'][lang]
            img = figure.find('.//img')
            link = figure.find('a')
            require(img is not None and img.get('alt')==caption and text(figure.find('figcaption')).strip()==caption
                    and link is not None and destination(rel,link.get('href',''))==
                    (lang+'/'+spec['preview_page']+'.html','example-'+name),
                    rel+': preview caption or code link differs for '+name)
        if slug=='installation':
            require('start-comparison' in expected and 'ggsave' in text(main_content),
                    rel+': getting started should draw and save the first plot')
            instructions = text(main_content)
            development = manifest.get('channel') == 'development'
            if development:
                check_development_installation(main_content, manifest.get('install_commit'), require, rel)
            else:
                require('remotes::install_github' in instructions, rel+': missing the package installation command')
            require('packageVersion("ggchord")' in instructions and
                    manifest.get('release_tag', 'v'+manifest['version']) in instructions and
                    manifest['version'] in instructions,
                    rel+': missing the matching version')
        blocks = [n for n in main_content.iter() if n.get('data-example-kind')]
        visible_examples = [name for name in expected if not specs[name].get('figure_only')]
        require(len(visible_examples)==len(blocks), f'{rel}: expected {len(visible_examples)} inline examples, found {len(blocks)}')
        snippets = [node for node in main_content.iter() if node.get('data-snippet')]
        snippet_ids = SNIPPET.findall(source)
        require([node.get('data-snippet') for node in snippets]==[key+':'+part for key,part in snippet_ids],
                rel+': case excerpts do not match the article')
        for node, (key,part) in zip(snippets,snippet_ids):
            require(text(node.find('.//pre/code'))==displayed_source(key,lang,part), rel+': incorrect case excerpt '+key+':'+part)
        actual_figs = [destination(rel,img.get('src','')) for fig in styled(main_content,'handbook-output','figure') for img in fig.iter('img')]
        for fig in [*visual_previews, *styled(main_content,'handbook-output','figure')]:
            for img in fig.iter('img'):
                key = Path(img.get('src','')).stem
                require((img.get('width'),img.get('height'))==png_dimensions.get(key),rel+': HTML dimensions differ from PNG '+key)
        require(actual_figs==[('assets/handbook/'+name+'.png','') for name in expected if specs[name]['kind']=='plot'],
                rel+': missing, reordered or unrelated handbook plot output')
        siblings = {a:b for parent in main_content.iter() for a,b in zip(parent, list(parent)[1:])}
        folded = {node: fold for fold in main_content.iter('details') for node in fold}
        counts['handbook_checkpoints'] += check_step_outputs(
            main_content, source, lang, rel, specs, site / 'assets/handbook', siblings, require, destination)
        for name in expected:
            if not specs[name].get('figure_only'):
                continue
            figure = next((f for f in styled(main_content,'handbook-output','figure')
                           if f.get('id') == 'example-' + name), None)
            script = f'/website/examples/{name}.R'
            require(figure is not None and any(a.get('href', '').endswith(script) for a in main_content.iter('a')),
                    rel+': figure-only example lacks its bookmarked figure or source link for '+name)
        for name,block in zip(visible_examples,blocks):
            handbook_inputs += 1
            kind = specs[name]['kind']
            copied = text(block.find('.//pre/code'))
            require(block.get('data-example-kind')==kind and copied==displayed_source(name,lang),
                    rel+': displayed R code differs from '+name)
            fold = folded.get(block)
            require((fold is not None) == specs[name].get('fold_code', False) and
                    (fold is None or fold.get('data-example-fold') == name),
                    rel+': incorrect code disclosure for '+name)
            result = siblings.get(fold if fold is not None else block)
            css = 'handbook-output' if kind=='plot' else 'data-output'
            require(result is not None and css in result.get('class','').split(),
                    rel+': expected '+kind+' output immediately after '+name)
            if result is not None and kind=='data':
                require(console_text(text(result.find('.//pre'))).strip()==console_text((site/'assets/handbook'/(name+'.txt')).read_text()).strip(),
                        rel+': displayed console output differs from '+name)
        if local=='index.html':
            hero = home['hero']
            home_actions = [a for block in styled(main_content,'home-actions') for a in block.iter('a')]
            require([(a.get('href'),text(a)) for a in home_actions]==
                    [(a['url'],a['label'][lang]) for a in hero['actions']] and len(home_actions)==2,
                    rel+': homepage should have two introduction links')
            require([text(p).strip() for p in styled(main_content,'home-description','p')]==[hero['description'][lang]] and
                    not styled(main_content,'home-logo','img') and (site/'assets/logo.webp').is_file(),rel+': homepage introduction differs from its source')
            require({'choose','chord','circular','collinear','learn','quick-start','results','versions','modules'} <= main_ids,
                    rel+': missing a homepage bookmark')
            cards = styled(main_content,'home-module','section')
            modules = home['modules']
            require([card.get('data-module') for card in cards]==[item['slug'] for item in modules] and
                    len(modules)==8 and [len(item['figures']) for item in modules]==[1,1,1,1,2,1,1,1],
                    rel+': expected eight dashboard modules and nine previews')
            for card,item in zip(cards,modules):
                pictures = styled(card,'home-preview','figure')
                keys = [Path(img.get('src','')).stem for preview in pictures for img in preview.iter('img')]
                require(keys==item['figures'],rel+': wrong flagship preview in '+item['slug'])
                anchor_id = 'home-'+item['slug']
                h2 = card.find(f'.//h2[@id="{anchor_id}"]')
                require(card.get('aria-labelledby')==anchor_id and h2 is not None and
                        numbered_link(h2)[1]==item['title'][lang],
                        rel+': missing or incorrect homepage group heading '+anchor_id)
                tabbed = item.get('mode') == 'tabs' and len(keys) > 1
                if tabbed:
                    tabs = styled(card, 'home-tab', 'button')
                    require([t.get('data-home-tab') for t in tabs] == keys,
                            rel+': homepage tab switcher does not match '+item['slug'])
                for idx, (key, preview) in enumerate(zip(keys, pictures)):
                    links_to_figure = styled(preview,'figure-link','a')
                    require(len(links_to_figure)==1,rel+': preview needs a full figure link')
                    if not (links_to_figure and key in previews):
                        continue
                    case = full_cases[previews[key]['full']]
                    ids = example_cases.get(case,[])
                    expected_figure = previews[key].get('full_example', ids[0] if len(ids)==1 else case.removesuffix('.html'))
                    anchor = links_to_figure[0]
                    if tabbed:
                        if idx == 0:
                            header_links = styled(h2,'home-case','a') if h2 is not None else []
                            require(len(header_links)==1 and header_links[0].get('href')==case and
                                    text(header_links[0])==item['title'][lang],
                                    rel+': tabbed homepage card header does not match default case '+key)
                        require(preview.get('data-case-url')==case,
                                rel+': tabbed homepage preview missing data-case-url for '+key)
                    else:
                        case_links = styled(preview if len(keys)>1 else h2,'home-case','a')
                        require(len(case_links)==1 and case_links[0].get('href')==case and
                                text(case_links[0])==(home['figure_titles'][key][lang] if len(keys)>1 else item['title'][lang]),
                                rel+': preview needs distinct case link for '+key)
                    require(anchor.get('data-code-url')==case and
                            anchor.get('aria-label')==home['figure_labels']['full'][lang]+' ('+home['figure_titles'][key][lang]+')' and expected_figure in ids and
                            destination(rel,anchor.get('href',''))==('assets/handbook/'+expected_figure+'.png',''),
                            rel+': homepage expanded image does not match case script for '+key)
                    title = home['figure_titles'][key][lang]
                    img = anchor.find('.//img')
                    require(img is not None and img.get('alt')==title,rel+': wrong homepage figure title '+key)
                    original = ROOT/previews[key]['file']
                    served = site/'assets'/original.name
                    require(served.is_file() and digest(served)==digest(original),rel+': homepage preview differs from source '+key)
        if '{{case-gallery}}' in source:
            linked_cases = []
            for card in styled(main_content,'gallery-card'):
                destinations = {a.get('href') for a in card.iter('a')}
                cases_here = destinations & set(example_cases)
                require(len(cases_here)==1 and len(destinations-cases_here)==1,rel+': gallery card lacks case/first-plot links')
                if len(cases_here)==1:
                    case = cases_here.pop()
                    linked_cases.append(case)
                    case_plots = example_cases[case]
                    images = [destination(rel,img.get('src','')) for img in card.iter('img')]
                    primary = case_plots[0] if len(case_plots)==1 else case.removesuffix('.html')
                    require(primary in case_plots and images==[('assets/handbook/'+primary+'.png','')],
                            rel+': gallery thumbnail differs from the complete example '+case)
            require(previews_here==['case-circular'] and
                    len(linked_cases)==len(set(linked_cases))==9 and set(linked_cases)==set(example_cases),
                    rel+': missing one of the nine public flagship cases')
        require(not re.search(r'\{\{(?:example:|snippet:|step:|preview:|case-gallery|manualhome|flagships:)',text(main_content)),
                rel+': unresolved handbook directive')
    all_html = set(identifiers)
    for lang in LANGUAGES:
        existing = {rel[len(lang)+1:] for rel in all_html if rel.startswith(lang+'/')}
        require(expected_pages<=existing,lang+': missing canonical pages '+str(sorted(expected_pages-existing)))
        for (function,arg),row in formals.items():
            require(bookmark(function,row['anchor']) in argument_terms.get((lang,row['topic'],arg),set()),
                    f'{lang}: {function}({arg}) anchor does not belong to the documented argument')
        search = read(site/lang/'search.json')
        if args.reference_only:
            search = [r for r in search if r['url'].startswith('reference/')]
        indexed = {urlsplit(r['url']).path for r in search}
        expected_indexed = reference_pages if args.reference_only else expected_pages
        require(indexed==expected_indexed,lang+': wrong search coverage '+str(sorted(indexed ^ expected_indexed)))
        group_destinations = {f'reference/index.html#index-{group}-{section}':
                              locales[lang]['groups'][group]['sections'][section]
                              for group, spec in manual['groups'].items()
                              for section in spec.get('sections', {})}
        group_hits = [row for row in search if row['url'].startswith('reference/index.html#index-')]
        require(len(group_hits)==len(group_destinations) and
                {row['url']: row['title'] for row in group_hits}==group_destinations and
                all(row.get('kind')=='tool' and row['title'] in row.get('queries', []) for row in group_hits),
                lang+': reference subsection search differs from the API index directory')
        function_hits = [r['url'] for r in search if r.get('kind')=='function']
        require(sorted(function_hits)==sorted(reference_urls),lang+': missing or duplicate function search results')
        parameter_hits = [r['url'] for r in search if r.get('kind')=='parameter']
        expected_hits = [api_path(r['topic'])+'#'+bookmark(r['topic'],r['anchor']) for r in parameters]
        require(sorted(parameter_hits)==sorted(expected_hits),lang+': parameter search destinations differ from the runtime formals')
        example_queries = {query: row['url'] for row in search if row.get('kind')=='tool'
                           for query in row.get('queries',[])}
        function_queries = {query: row['url'] for row in search if row.get('kind')=='function'
                            for query in row.get('queries',[])}
        parameter_queries = {query: row['url'] for row in search if row.get('kind')=='parameter'
                             for query in row.get('queries',[])}
        for name in api:
            require(function_queries.get(name)==api_path(name)+'#'+bookmark(name),
                    f'{lang}: exact function search must open its signature for {name}')
            for key in api[name]['defaults']:
                anchor = bookmark(name,formals[name,key]['anchor'])
                require(parameter_queries.get(f'{name} {key}')==api_path(name)+'#'+anchor,
                        f'{lang}: exact parameter search must open {name}({key})')
            phrase = name+' '+('rules' if lang=='en' else '规则')
            anchor = name+'-ref-details' if owner[name] in shared_articles else 'ref-details'
            require(example_queries.get(phrase)==api_path(name)+'#'+anchor,
                    f'{lang}: behavior search must open this member’s rule for {name}')
            phrase = name+' '+('example' if lang=='en' else '示例')
            anchor = 'example-'+name if name in shared_articles else bookmark(name,'ref-examples')
            require(example_queries.get(phrase)==api_path(name)+'#'+anchor,
                    f'{lang}: example search must open the relevant position for {name}')
        for row in search:
            remember(lang+'/search.json',row['url'])
        counts['search_results_'+lang] = len(search)
    for page in (reference_pages if args.reference_only else expected_pages):
        require(body_anchors.get('en/'+page)==body_anchors.get('zh/'+page),page+': mismatched bilingual article anchors')
    pairs = {}
    for topic in api:
        if not all((lang,topic) in references for lang in LANGUAGES):
            errors.append(topic+': missing native clipboard input')
            continue
        pairs[topic] = [references[(lang,topic)] for lang in LANGUAGES]
        en_sigs,zh_sigs = [signatures[(lang,topic)] for lang in LANGUAGES]
        require(len(en_sigs)==len(zh_sigs),topic+': different signature counts')
        for i,pair in enumerate(zip(en_sigs,zh_sigs)):
            pairs[topic+' signature '+str(i)] = pair
        require(figures[('en',topic)]==figures[('zh',topic)],topic+': bilingual example plots differ')
    scripts_for_comparison(pairs)
    for key in retired_api:
        for prefix in ('','en/','zh/'):
            start = prefix+key
            mapping = migrations[key]
            for fragment in {'', 'ref-examples', *mapping}:
                suffix = '#'+fragment if fragment else ''
                dest = mapping.get(fragment, mapping[''])
                remember((prefix or 'en/')+'index.html', dest)
                cases.add((start+suffix,(prefix or 'en/') + dest))
            require(start in scripts,start+': missing documentation redirect')
            fallback = Document(site/start).root if (site/start).is_file() else ET.Element('body')
            targets = {destination(start,a.get('href','')) for a in fallback.iter('a')}
            for language in ([prefix[:2]] if prefix else LANGUAGES):
                require(target('index.html',language+'/'+migrations[key]['']) in targets,
                        start+': missing localized fallback for '+language)
    for lang in LANGUAGES:
        for old,mapping in migrations.items():
            source = lang+'/'+old
            if old in retired_api or (args.reference_only and not old.startswith('reference/')):
                continue
            for frag, dest in mapping.items():
                if not dest:
                    continue
                start = source+('#'+frag if frag else '')
                end = lang+'/'+dest
                if start==end:
                    continue
                remember(lang+'/index.html', dest)
                cases.add((start,end))
                require(source in scripts,source+': registered migration lacks a redirect')
    published = {r['path'] for r in read(ROOT/'tools/site-audit/baseline.json')['urls']}
    removed_parameter_index = {'parameter-atlas.html', 'en/parameter-atlas.html', 'zh/parameter-atlas.html'}
    require(not removed_parameter_index & all_html, 'The removed parameter index is present in the build')
    for name in (published | set(read(WEB/'historical-pages.json'))) - removed_parameter_index:
        if args.reference_only and not re.match(r'(?:(?:en|zh)/)?reference/',name):
            continue
        require(name in all_html, name+': missing historical URL')
    for path,dest in routes.items():
        if path=='404.html' or (args.reference_only and not path.startswith('reference/')):
            continue
        resolved = remember('index.html',dest)
        require(path in all_html and path in scripts,path+': missing legacy redirect')
        if resolved is None:
            continue
        name,fragment = resolved
        prefix,_,local = name.partition('/')
        if prefix in LANGUAGES and local in migrations:
            mapping = migrations[local]
            final = mapping.get(fragment, mapping.get('') if local in alias_pages else None)
            if final:
                dest = prefix+'/'+final
        if prefix in LANGUAGES and local in aliases:
            topic = aliases[local]
            dest = prefix+'/'+api_path(topic)+'#'+bookmark(topic,fragment)
        cases.add((path,dest))
    for name in retired:
        if args.reference_only and not name.startswith('reference/'):
            continue
        require(name in scripts,name+': historical page must redirect')
    existing_reference_names = {alias for aliases in rd.values() for alias in aliases} | set(api) | {'index'}
    for name in read(WEB/'historical-pages.json'):
        if not name.startswith('reference/') or name in retired_api or Path(name).stem in existing_reference_names:
            continue
        fallback = Document(site/name).root if (site/name).is_file() else ET.Element('body')
        targets = {destination(name,a.get('href','')) for a in fallback.iter('a')}
        for lang in LANGUAGES:
            selected = [t for t in targets if t and t[0]==lang+'/'+pages['migration']['canonical_path']]
            require(len(selected)==1,name+': missing localized fallback to version selection for '+lang)
            if lang=='en' and selected:
                filename,fragment = selected[0]
                cases.add((name,filename+('#'+fragment if fragment else '')))
    for local,topic in aliases.items():
        for lang in LANGUAGES:
            old, canonical = lang+'/'+local, lang+'/'+api_path(topic)
            require(old in scripts and old not in body_anchors,old+': expected a function redirect')
            require((canonical,bookmark(topic)) in {destination(old,a.get('href',''))
                    for a in Document(site/old).root.iter('a')} if (site/old).is_file() else False,
                    old+': missing fallback link to this function')
            # Retain the old URL and its section/parameter bookmarks, even
            # when nobody currently links to that particular argument.
            stem = topic+'-'
            fragments = {anchor[len(stem):] for anchor in identifiers.get(canonical,()) if anchor.startswith(stem)}
            for fragment in {'','main','api-'+topic,'example-'+topic,*fragments}:
                suffix = '#'+fragment if fragment else ''
                target_fragment = 'ref-examples' if fragment=='example-'+topic else fragment
                end = canonical+'#'+bookmark(topic,target_fragment)
                cases.add((old+suffix,end))
                if lang=='en':
                    cases.add((local+suffix,end))
    for source, moves in moved_bookmarks.items():
        for old, (page, anchor) in moves.items():
            require(anchor in identifiers.get(page,set()),source+': missing moved bookmark '+old)
            cases.add((source+'#'+old,page+'#'+anchor))
            if source.startswith('en/'):
                cases.add((source.removeprefix('en/')+'#'+old,page+'#'+anchor))
    for origin,url,name,anchor in links:
        dest = site/name
        require(dest.is_file(),origin+': missing local URL '+url)
        if anchor and name.endswith('.html'):
            lang, _, local = name.partition('/')
            root_ref = lang=='reference'
            if root_ref:
                lang, local = 'en', name
            if anchor in moved_bookmarks.get(lang+'/'+local,{}):
                page, fragment = moved_bookmarks[lang+'/'+local][anchor]
                cases.add((name+'#'+anchor,page+'#'+fragment))
            elif local in retired_api:
                mapping = migrations[local]
                page, fragment = target(lang+'/index.html', mapping.get(anchor, mapping['']))
                require(fragment in identifiers.get(page,set()),origin+': missing migrated fragment '+url)
                cases.add((name+'#'+anchor,page+'#'+fragment))
            elif local in aliases:
                topic = aliases[local]
                resolved = lang+'/'+api_path(topic)
                end = bookmark(topic,'ref-examples' if anchor=='example-'+topic else anchor)
                require(end in identifiers.get(resolved,set()),origin+': missing redirected fragment '+url)
                cases.add((name+'#'+anchor,resolved+'#'+end))
            elif root_ref and local in reference_pages:
                require(anchor in identifiers.get(lang+'/'+local,set()),origin+': missing redirected fragment '+url)
                cases.add((name+'#'+anchor,lang+'/'+local+'#'+anchor))
            else:
                require(anchor in identifiers.get(name,set()),origin+': missing fragment '+url)
    if not errors:
        run_redirects(scripts, sorted(cases))
    counts.update(api_topics=len(api), api_family_pages=len(families), parameter_rows=len(formals),
                  ellipsis_rows=sum(arg=='...' for _,arg in formals),
                  dotted_argument_rows=sum('.' in arg and arg!='...' for _,arg in formals),
                  local_urls=len(links), redirect_cases=len(cases),
                  api_figures_en=sum(len(v) for (lang,_),v in figures.items() if lang=='en'),
                  api_figures_zh=sum(len(v) for (lang,_),v in figures.items() if lang=='zh'))
    if not args.reference_only:
        counts.update(handbook_pages=len(pages), handbook_inputs=handbook_inputs,
                      unique_examples=len(specs), handbook_plots=len(plots))
    if args.report:
        source = dict(api_manifest_sha256=digest(site/'api-reference-manifest.json')) if args.reference_only else dict(
            source_commit=manifest.get('source_commit'))
        args.report.write_text(json.dumps(dict(**source, validator_sha256=digest(Path(__file__)),
            counts=counts, errors=errors),ensure_ascii=False,indent=2)+'\n')
    if errors:
        raise SystemExit('\n'.join(dict.fromkeys(errors)))
    print('PASS:',json.dumps(counts,sort_keys=True))


if __name__=='__main__':
    main()
