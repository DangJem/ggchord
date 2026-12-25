#!/usr/bin/env python3
"""Build paired package-native documentation; evaluate reference examples, never knit vignettes."""
import argparse
import hashlib
import html
import json
import os
import re
import shutil
import subprocess
import time
import tempfile
from datetime import datetime, timezone
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from local_paths import cache_dir, use_local_temp
from site_cache import Cache, runtime, key as cache_key, shell_inputs, inputs as cache_inputs
from website.search import search_records
from website.source_links import github_install_commit, installation_markdown, tracked_paths
from website import ROOT
from website.handbook import WEB, displayed_source, expand, manifest, record_step_outputs
from website.reference_manual import (build as build_api_reference, prepare as prepare_api_reference,
                                      write_family_redirects, write_reference_redirect)
from website.registry import pages

PAGES = pages()
DATA_SOURCES = ('website-data-sources.tsv', 'flagship-data-sources.tsv')

class PageText(__import__('html.parser',fromlist=['HTMLParser']).HTMLParser):
    def __init__(self,text):
        super().__init__();self.parts=[];self.stack=[];self.ignored=0;self.feed(text)
    def handle_starttag(self,tag,attrs):
        values=dict(attrs)
        excluded=bool(self.ignored) or tag in ['nav','script','style','pre','summary','h1'] or bool(
            {'chapter-drawer','page-outline','candidate-note','breadcrumb','example-actions'} & set(values.get('class','').split()))
        if tag not in ['area','base','br','col','embed','hr','img','input','link','meta','param','source','track','wbr']:
            self.stack.append((tag,excluded));self.ignored+=int(excluded)
    def handle_endtag(self,tag):
        for i in range(len(self.stack)-1,-1,-1):
            if self.stack[i][0]==tag:
                self.ignored-=sum(int(skip) for _,skip in self.stack[i:])
                del self.stack[i:];break
    def handle_data(self,data):
        if not self.ignored:self.parts.append(data)

def public_files(paths):
    """Select regular, repository-owned files without following local symlinks."""
    tracked = tracked_paths()
    for path in sorted(set(paths)):
        relative = path.relative_to(ROOT)
        if relative.as_posix() not in tracked or any(part.startswith('.') for part in relative.parts):
            continue
        if path.resolve() != path:
            raise ValueError(f'Expected a regular repository file at {relative}')
        if path.is_file():
            yield path


def example_data_inputs(script_text, all_data, all_ext):
    """Hash only data/inst/example files referenced by an individual handbook example."""
    paths = []
    for stem, path in all_data.items():
        if re.search(rf'(?<![A-Za-z0-9_.]){re.escape(stem)}(?![A-Za-z0-9_.])', script_text):
            paths.append(path)
    for rel, path in all_ext.items():
        if rel in script_text or path.name in script_text:
            paths.append(path)
    for helper in re.findall(r'source\(["\'](plasmid/[^"\']+)["\']\)', script_text):
        candidate = WEB / 'examples' / helper
        if candidate.is_file():
            paths.append(candidate)
    return cache_inputs(paths)


def render_handbook_examples(assets, cache, environment):
    output = assets / 'handbook'
    output.mkdir(parents=True, exist_ok=True)
    shared = cache_inputs(list((ROOT/'R').iterdir()) +
                          [ROOT/'DESCRIPTION', ROOT/'NAMESPACE', ROOT/'tools/website/draw-handbook.R'])
    all_data = {p.stem: p for p in (ROOT/'data').glob('*.rda')}
    all_ext = {p.relative_to(ROOT).as_posix(): p
               for folder in ('examples', 'inst')
               for p in (ROOT/folder).rglob('*') if p.is_file()}
    identities = {}
    missing = []
    for name, spec in manifest().items():
        source_text = displayed_source(name, 'en')
        identity = dict(runtime=cache_key(environment), inputs=shared,
                        data_inputs=example_data_inputs(source_text, all_data, all_ext),
                        source=source_text, specification=spec)
        identities[name] = identity
        target = output / ('.cached-' + name)
        if cache.restore('handbook', identity, target):
            for file in target.iterdir():
                shutil.copy2(file, output/file.name)
        else:
            missing.append(name)
    if missing:
        env = {**os.environ, 'GGCHORD_RENDER_JOBS': str(os.environ.get('GGCHORD_RENDER_JOBS', '6'))}
        subprocess.run(['Rscript', '--vanilla', 'tools/website/draw-handbook.R',
                        str(ROOT), str(output), *missing], cwd=ROOT, env=env, check=True)
        for name in missing:
            folder = output / ('.cached-' + name)
            folder.mkdir(exist_ok=True)
            files = [p for p in output.iterdir() if p.is_file() and
                     (p.stem == name or p.stem.startswith(name + '--'))]
            if not files:
                raise RuntimeError('No output for handbook example ' + name)
            for file in files:
                shutil.copy2(file, folder/file.name)
            cache.stage('handbook', identities[name], folder)
    hashes = {}
    for name, spec in manifest().items():
        if spec['kind'] == 'plot':
            script = (displayed_source(name, 'en') + '\n').encode()
            png = output / (name + '.png')
            hashes[name] = dict(source_sha256=hashlib.sha256(script).hexdigest(),
                                png_sha256=hashlib.sha256(png.read_bytes()).hexdigest())
    for folder in output.glob('.cached-*'):
        shutil.rmtree(folder)
    (output / 'rendered.json').write_text(json.dumps(hashes, indent=2) + '\n')
    record_step_outputs(output)


def render_source_snapshot():
    """Inputs consumed by rendering; audit outputs can still be written."""
    roots = [WEB, ROOT/'R', ROOT/'man', ROOT/'data', ROOT/'vignettes']
    files = {p for root in roots for p in root.rglob('*') if p.is_file()
             and '__pycache__' not in p.parts and
             not any(part.startswith('.') for part in p.relative_to(ROOT).parts)}
    files.update(public_files(ROOT.glob('*.md')))
    files.update(ROOT/row['file'] for row in json.loads((WEB/'home-previews.json').read_text()))
    files.update(p for p in (ROOT/'tools/website').iterdir() if p.suffix in {'.py', '.R'})
    for folder in ('inst','src'):
        files.update(public_files((ROOT/folder).rglob('*')))
    files.update(public_files((ROOT/'examples').rglob('*')))
    files.update(ROOT/name for name in [
        'DESCRIPTION', 'NAMESPACE', 'LICENSE', 'LICENSE.md', '_pkgdown.yml',
        'tools/build-website.py', 'tools/site_cache.py',
        'tools/render-website.R', 'tools/finalize-website.R',
        'tools/website-dependencies.R', 'tools/check-documentation.py', 'tools/site-audit/check-built.py',
        'tools/sync-website-languages.py', 'man/figures/logo.png', 'man/figures/logo.svg'])
    files.update(ROOT/'data-raw'/name for name in (
        *DATA_SOURCES, 'generate_flagship_data.R', 'prepare-dotplot-alignments.sh',
        'dotplot-all-pairs.tsv'))
    return {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sorted(files)}


def assert_render_source_snapshot(snapshot, input_hashes):
    current_inputs = {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                      for name in input_hashes}
    if render_source_snapshot() != snapshot or current_inputs != input_hashes:
        raise RuntimeError('Website source inputs changed during the build; '
                           'retain partial files but do not mark the build complete.')


def replace_preview(out, preview, previous):
    if preview.is_symlink():
        raise RuntimeError('Refusing a symlink output directory')
    if preview.exists():
        preview.rename(previous)
    try:
        out.rename(preview)
    except OSError:
        if previous.exists():
            previous.rename(preview)
        raise


def install_preview(out, preview):
    if out.stat().st_dev == preview.parent.stat().st_dev:
        replace_preview(out, preview, out.parent / 'previous')
        return
    # Only the verified final site crosses volumes. Keep the swap and rollback
    # on the preview volume, after the copy has completed.
    swap = Path(tempfile.mkdtemp(prefix='.site-swap-', dir=preview.parent))
    previous = swap / 'previous'
    try:
        candidate = shutil.copytree(out, swap / 'site')
        replace_preview(candidate, preview, previous)
    except BaseException:
        if previous.exists():
            print(f'Previous preview retained at {previous}', flush=True)
        else:
            shutil.rmtree(swap)
        raise
    shutil.rmtree(swap)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--reference-only',action='store_true',
                        help='Build the paired API manual and run its examples')
    parser.add_argument('--publication',action='store_true')
    parser.add_argument('--render-jobs',type=int,choices=range(1,11),default=6,
                        help='Maximum concurrent native R workers (default: 6)')
    parser.add_argument('--render-batch-size',type=int,choices=range(1,65),default=4,
                        help='Topics/articles per independent R worker (default: 4)')
    parser.add_argument('--no-cache',action='store_true',help='Force fresh native rendering; do not read or stage cached results')
    args=parser.parse_args()
    if args.reference_only:
        if args.publication:
            parser.error('--reference-only builds a local preview')
        use_local_temp()
        os.environ['GGCHORD_RENDER_JOBS'] = str(args.render_jobs)
        build_api_reference(ROOT/'.site')
        return
    use_local_temp()
    os.environ['TZ'] = 'UTC'
    os.environ['GGCHORD_RENDER_JOBS'] = str(args.render_jobs)
    preview = ROOT / '.site'
    if preview.is_symlink():
        raise SystemExit('Refusing a symlink output directory')
    scratch = cache_dir() / 'website-builds'
    scratch.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix='build-site-', dir=scratch))
    out = work / 'site'
    out.mkdir()
    try:
        build_site(out, args)
        publication_check = ['--require-install-commit'] if args.publication else []
        subprocess.run(['python3', 'tools/site-audit/check-built.py', '--site', str(out),
                        '--report', str(out/'static-audit.json'), *publication_check],
                       cwd=ROOT, check=True)
        install_preview(out, preview)
    except BaseException:
        print(f'Unfinished website build retained at {work}', flush=True)
        raise
    shutil.rmtree(work)
    print(f'Verified the bilingual website at {preview}')


def build_site(out, args):
    build_started = time.monotonic()
    metadata=json.loads((WEB/'version.json').read_text())
    metadata['source_commit'] = subprocess.check_output(
        ['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip()
    if metadata['channel'] == 'development':
        dirty = bool(subprocess.check_output(['git','status','--porcelain'], cwd=ROOT))
        metadata['install_commit'] = github_install_commit(metadata['source_commit'], dirty, os.environ)
        if metadata['install_commit']:
            metadata['runtime_source_commit'] = metadata['install_commit']
            metadata['installation'] = 'Install the exact GitHub revision in install_commit; verify RemoteSha.'
        elif args.publication:
            raise RuntimeError('Development publication needs a clean, matching official GitHub revision')
    subprocess.run(["python3", "tools/check-documentation.py", "--source-only"], cwd=ROOT, check=True)
    render_snapshot = render_source_snapshot()
    assets = out / 'assets'
    assets.mkdir()
    cache = Cache(out,enabled=not args.no_cache)
    environment = runtime() if not args.no_cache else {}
    shell_identity = dict(schema=1,runtime=cache_key(environment),inputs=shell_inputs())
    diagnostics = cache_dir() / 'website-diagnostics'
    diagnostics.mkdir(parents=True, exist_ok=True)
    (diagnostics/'cache-runtime.json').write_text(json.dumps(environment,sort_keys=True)+'\n')
    (diagnostics/'cache-inputs.json').write_text(json.dumps(dict(shell=shell_identity),sort_keys=True)+'\n')
    cache.write()
    timings = dict(status='in_progress', phases={}, workers={})
    def save_timings():
        timings['elapsed_seconds'] = round(time.monotonic() - build_started, 3)
        (out/'build-timings.json').write_text(json.dumps(timings, indent=2)+'\n')
    def phase(name, started):
        elapsed = round(time.monotonic() - started, 3)
        timings['phases'][name] = elapsed
        save_timings()
        print(f'Completed {name}: {elapsed:.1f}s', flush=True)
    phase('source_preflight', build_started)
    preparation_started = time.monotonic()
    metadata.update(build_time=datetime.now(timezone.utc).isoformat(),
        example_runtime=subprocess.check_output(['Rscript','--vanilla','-e',
          'cat(R.version.string, "; ggplot2 ", as.character(packageVersion("ggplot2")), sep="")'],cwd=ROOT,text=True).strip(),
        deployment='prepared for authorized deployment; builder does not deploy' if args.publication else 'local preview; not deployed')
    (out/'build-metadata.json').write_text(json.dumps(metadata,indent=2)+'\n')
    for name in ('logo.webp', 'favicon.png', 'icon.json', 'site.css', 'site.js'):
        shutil.copy2(WEB/'assets'/name, assets/name)
    for name in ('logo.png', 'logo.svg'):
        shutil.copy2(ROOT/'man/figures'/name, assets/name)
    diagrams_src = WEB/'assets'/'diagrams'
    if diagrams_src.is_dir():
        diagrams_dst = assets/'diagrams'
        diagrams_dst.mkdir(exist_ok=True)
        for diagram in sorted(diagrams_src.glob('*.png')):
            shutil.copy2(diagram, diagrams_dst/diagram.name)
    for row in json.loads((WEB/'home-previews.json').read_text()):
        source = ROOT/row['file']
        shutil.copy2(source, assets/source.name)
    for name in DATA_SOURCES:
        shutil.copy2(ROOT/'data-raw'/name, assets/name)
    shutil.copy2(ROOT/'NEWS.md', assets/'NEWS.md')
    shutil.copy2(WEB/'ASSET-SOURCES.md', assets/'ASSET-SOURCES.md')
    subprocess.run(['Rscript', '--vanilla', 'tools/website/parameter-directory.R',
                    str(ROOT), str(out/'parameter-directory.json')], cwd=ROOT, check=True)
    build_lib = out.parent / 'r-lib'
    build_lib.mkdir(parents=True, exist_ok=True)
    r_bin = Path(subprocess.check_output(['Rscript', '--vanilla', '-e', 'cat(R.home("bin"))'], cwd=ROOT, text=True).strip())
    subprocess.run([str(r_bin / 'R'), 'CMD', 'INSTALL', '--no-html', '--no-multiarch',
                    '-l', str(build_lib), str(ROOT)], cwd=ROOT, check=True)
    os.environ['GGCHORD_BUILD_LIB'] = str(build_lib)
    os.environ.setdefault('GGCHORD_REFERENCE_JOBS', str(args.render_jobs))
    render_handbook_examples(assets, cache, environment)
    input_hashes = {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
                    for path in sorted((WEB/'examples').glob('*.R'))}
    assert_render_source_snapshot(render_snapshot, input_hashes)
    (out/'source-snapshot.json').write_text(json.dumps(dict(
        status='started; completion unverified', render_inputs=render_snapshot,
        archive_inputs=input_hashes),indent=2)+'\n')
    pandoc_dir=subprocess.check_output(['Rscript','-e','cat(rmarkdown::find_pandoc()$dir)'],cwd=ROOT,text=True).strip()
    reference_pages, reference_search = prepare_api_reference(out, str(Path(pandoc_dir)/'pandoc'), cache, environment)
    phase('asset_preparation', preparation_started)
    markdown_started = time.monotonic()
    payload={lang:[] for lang in ['en','zh']}
    for lang in payload:
        for page in PAGES:
            if page['slug']=='reference' or page.get('kind')=='alias':continue
            source = (WEB/lang/(page['slug']+'.md')).read_text()
            if page['slug'] == 'installation' and metadata['channel'] == 'development':
                source = installation_markdown(source, metadata['install_commit'])
            md=expand(source,lang,base='../assets',output=assets/'handbook')
            md_identity = dict(schema=1,language=lang,slug=page['slug'],markdown=md,pandoc=environment.get('pandoc'),generator='markdown+pipe_tables+header_attributes/html5/wrap-none')
            body_dir=out/'.native-markdown'/lang/page['slug']
            if cache.restore('markdown',md_identity,body_dir):
                body=(body_dir/'body.txt').read_text()
            else:
                body=subprocess.check_output([str(Path(pandoc_dir)/'pandoc'),'--from=markdown+pipe_tables+header_attributes',
                    '--to=html5','--wrap=none'],input=md,text=True)
                body_dir.mkdir(parents=True,exist_ok=True);(body_dir/'body.txt').write_text(body)
                cache.stage('markdown',md_identity,body_dir)
            headings=re.findall(r'<h[23] id="([^"]+)"[^>]*>(.*?)</h[23]>',body,re.S)
            toc=''.join(f'<li><a href="#{a}">{re.sub("<[^>]+>","",t)}</a></li>' for a,t in headings)
            sidebar=('<h2>本页目录</h2>' if lang=='zh' else '<h2>On this page</h2>')+'<ul class="toc-list">'+toc+'</ul>'
            payload[lang].append(dict(slug=page['slug'],title=page['title'][lang],body=body,sidebar=sidebar))
    for lang in payload:
        payload[lang].extend(reference_pages[lang])
    article_identities={lang:{page['slug']:dict(shell=shell_identity,language=lang,page=page) for page in payload[lang]} for lang in payload}
    # Initialization refreshes legal/home/template assets before restoring raw pages.
    for lang in payload:
        subprocess.run(['Rscript','--vanilla','tools/render-website.R',lang,'--part=init',f'--site={out}'],cwd=ROOT,check=True,stdout=subprocess.DEVNULL)
        missing=[]
        for page in payload[lang]:
            target=out/'.native-article'/lang/page['slug']
            if cache.restore('article',article_identities[lang][page['slug']],target):
                page_path = out / lang / (page['slug']+'.html')
                page_path.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(target/'page.txt',page_path)
            else:missing.append(page)
        payload[lang]=missing
    (out/'page-content.json').write_text(json.dumps(payload,ensure_ascii=False)+'\n')
    phase('markdown_conversion', markdown_started)
    rendering_started = time.monotonic()
    # Locales and article batches write disjoint .html files and share only immutable source files.
    languages = ['en', 'zh']
    jobs_by_lang = {
        lang: [['--part=articles', '--offset=' + str(i), '--count=' + str(args.render_batch_size)]
               for i in range(0, len(payload[lang]), args.render_batch_size)]
        for lang in languages
    }
    tasks = [(lang, index, options, len(jobs_by_lang[lang]))
             for lang in languages
             for index, options in enumerate(jobs_by_lang[lang])]

    def run_batch(task):
        lang, index, options, total = task
        worker_started = time.monotonic()
        print(f'Starting {lang} worker {index + 1}/{total}: ' + ' '.join(options), flush=True)
        attempts = []
        batch_logs = []
        for attempt in (1, 2):
            suffix = '' if attempt == 1 else '-retry'
            logfile = out / f'{lang}-worker-{index}{suffix}.log'
            with logfile.open('w') as log:
                result = subprocess.run(
                    ['Rscript', '--vanilla', 'tools/render-website.R', lang, f'--site={out}', *options],
                    cwd=ROOT, stdout=log, stderr=subprocess.STDOUT
                )
            batch_logs.append(logfile.read_text())
            attempts.append(dict(return_code=result.returncode, log=logfile.name))
            if not result.returncode:
                break
            if attempt == 1:
                assert_render_source_snapshot(render_snapshot, input_hashes)
                print(f'Retrying {lang} worker {index + 1} after exit {result.returncode}', flush=True)
        elapsed = round(time.monotonic() - worker_started, 3)
        print(f'Completed {lang} worker {index + 1}/{total}: {elapsed:.1f}s, exit {result.returncode}', flush=True)
        record = dict(options=options, return_code=result.returncode, log=logfile.name,
                      attempts=attempts, elapsed_seconds=elapsed)
        return lang, index, record, '\n'.join(batch_logs)

    with ThreadPoolExecutor(max_workers=args.render_jobs) as pool:
        batch_outputs = list(pool.map(run_batch, tasks))

    statuses = {}
    for lang in languages:
        lang_items = sorted([item for item in batch_outputs if item[0] == lang], key=lambda item: item[1])
        results = [item[2] for item in lang_items]
        logs = [item[3] for item in lang_items]
        (out / (lang + '-workers.json')).write_text(json.dumps(results, indent=2) + '\n')
        (out / (lang + '-build.log')).write_text('\n'.join(logs))
        statuses[lang] = 0 if len(results) == len(jobs_by_lang[lang]) and all(r['return_code'] == 0 for r in results) else 1
    (out/'render-processes.json').write_text(json.dumps(dict(
        render_jobs=args.render_jobs, return_codes=statuses),indent=2)+'\n')
    phase('native_rendering', rendering_started)
    timings['workers'] = {lang: json.loads((out/(lang+'-workers.json')).read_text()) for lang in languages}
    save_timings()
    combined='\n'.join((out/(lang+'-build.log')).read_text() for lang in languages)
    (out/'build.log').write_text(combined)
    if any(statuses.values()):
        timings['status'] = 'renderers_failed'
        save_timings()
        raise SystemExit('Native locale renderers failed: '+json.dumps(statuses)+'\n'+combined[-7000:])
    # Stage raw output before finalization mutates menus, anchors and page shells.
    for lang in languages:
        for page in payload[lang]:
            folder=out/'.native-article'/lang/page['slug'];folder.mkdir(parents=True,exist_ok=True)
            shutil.copy2(out/lang/(page['slug']+'.html'),folder/'page.txt')
            cache.stage('article',article_identities[lang][page['slug']],folder)
    shutil.rmtree(out/'.native-article',ignore_errors=True)
    shutil.rmtree(out/'.native-markdown',ignore_errors=True)
    finishing_started = time.monotonic()
    try:
        assert_render_source_snapshot(render_snapshot, input_hashes)
        finalize(out,args,render_snapshot,input_hashes,reference_search)
    except Exception:
        timings['status'] = 'audit_or_finalization_failed'
        save_timings()
        raise
    phase('output_audit_and_finalization', finishing_started)
    timings['status'] = 'complete'
    save_timings()

def page_redirect_script(mapping, default_for_unknown):
    fallback = 'm[""]' if default_for_unknown else 'null'
    return ('<script>(function(){const m='+json.dumps(mapping, ensure_ascii=False)+';'
            'function go(){let f=location.hash.slice(1);try{f=decodeURIComponent(f)}catch(e){}'
            'const d=Object.prototype.hasOwnProperty.call(m,f)?m[f]:'+fallback+';'
            'if(d && d!==location.pathname.split("/").pop()+location.hash)location.replace(d)}'
            'go();addEventListener("hashchange",go)})()</script>')


def finalize(out,args,render_snapshot,input_hashes,reference_search):
    inputs=[ROOT/name for name in input_hashes]
    assets=out/'assets'
    metadata=json.loads((out/'build-metadata.json').read_text())
    # Post-process using the same XML library used by pkgdown; no hand-built page shell.
    subprocess.run(['Rscript','tools/finalize-website.R', f'--site={out}', 'publication' if args.publication else 'preview'],cwd=ROOT,check=True)
    write_family_redirects(out, json.loads((out/'api-reference-manifest.json').read_text())['families'])
    migrations=json.loads((WEB/'page-migrations.json').read_text())
    shutil.copy2(WEB/'page-migrations.json',assets/'page-migrations.json')
    for lang in ['en','zh']:
        for page in PAGES:
            name=page['slug']+'.html'
            mapping=migrations.get(name,{'':page['canonical_path']})
            alias = page.get('kind')=='alias' or page['slug']=='reference'
            script=page_redirect_script(mapping, default_for_unknown=alias)
            path=out/lang/name
            if alias:
                links=''.join('<li><a href="'+html.escape(dest,quote=True)+'">'+html.escape(anchor or page['title'][lang])+'</a></li>' for anchor,dest in mapping.items())
                path.write_text('<!doctype html><html lang="'+('zh-Hans' if lang=='zh' else 'en')+'"><meta charset="utf-8"><title>Moved · ggchord</title><h1>'+('章节已迁移' if lang=='zh' else 'Section moved')+'</h1><p>'+('旧章节的具体新位置如下。' if lang=='zh' else 'Find the exact destination of each old section below.')+'</p><ul>'+links+'</ul>'+script+'</html>')
            elif name in migrations:
                path.write_text(path.read_text().replace('</head>',script+'</head>',1))
    # Keep project presentation files identical to the source digested by finalization.
    for name in ['site.css','site.js']: shutil.copy2(WEB/'assets'/name,assets/name)
    extra_migrations=set(migrations)-{p['slug']+'.html' for p in PAGES}
    retired_references = {name for name in extra_migrations
                          if name.startswith('reference/')}
    for lang in ['en','zh']:
        for name in extra_migrations:
            mapping=migrations[name]
            if not mapping.get(''):continue
            path = out/lang/name
            path.parent.mkdir(parents=True, exist_ok=True)
            targets = {anchor: os.path.relpath(out/lang/dest, path.parent)
                       for anchor, dest in mapping.items()}
            if name in retired_references:
                write_reference_redirect(out, path, mapping, (lang,))
                continue
            script=page_redirect_script(targets, default_for_unknown=True)
            path.write_text('<!doctype html><html lang="'+('zh-Hans' if lang=='zh' else 'en')+'"><meta charset="utf-8"><title>ggchord</title>'+script+'<a href="'+html.escape(targets[''], quote=True)+'">Continue / 继续</a></html>')
    for lang in ['en','zh']:
        index=[]
        for path in sorted((out/lang).rglob('*.html')):
            if path.parent == out/lang/'reference':
                continue
            if str(path.relative_to(out/lang)) in extra_migrations or path.name=='reference.html' or any(p['slug']+'.html'==str(path.relative_to(out/lang)) and p.get('kind')=='alias' for p in PAGES):continue
            content=path.read_text()
            title=html.unescape(re.search(r'<title>(.*?)</title>',content,re.S)[1]).split(' • ')[0]
            main=re.search(r'<main\b[^>]*>(.*?)</main>',content,re.S)
            text=' '.join(PageText(main[1] if main else content).parts)
            index.append(dict(url=str(path.relative_to(out/lang)),title=title,text=re.sub(r'\s+',' ',text)))
        (out/lang/'search.json').write_text(json.dumps(search_records(out,lang,index) + reference_search[lang],ensure_ascii=False)+'\n')
    # Stable historical paths remain usable after a future, separately authorized cutover.
    topics=json.loads((out/'api-reference-manifest.json').read_text())['topics']
    routes={'index.html':'en/index.html','articles/ggchord_vignette.html':'en/formats.html',
        'articles/ggchord_guide_hans.html':'zh/formats.html','reference/index.html':'en/reference/index.html','news/index.html':'assets/NEWS.md'}
    routes.update({'reference/'+s+'.html':'en/reference/'+s+'.html' for s in topics})
    # Keep the retired public names out of canonical search and reference lists.
    # Their localized redirects lead to version selection.
    routes.update({name: 'en/'+name for name in extra_migrations if name.startswith('reference/')})
    aliases={a:p.stem for p in (ROOT/'man').glob('*.Rd')
             for a in re.findall(r'\\alias\{([^}]+)\}',p.read_text())}
    for rel in json.loads((WEB/'historical-pages.json').read_text()):
        if rel.startswith('reference/') and Path(rel).stem not in topics and aliases.get(Path(rel).stem) in topics:
            routes[rel]='en/reference/'+aliases[Path(rel).stem]+'.html#ref-usage'
    routes.update({name:'en/'+name for name in ['authors.html','LICENSE.html','LICENSE-text.html']})
    routes.update({'README-Hans.html':'zh/index.html','DESIGN-ROADMAP.html':'en/about.html',
                   'articles/index.html':'en/modes.html'})
    for old,target in routes.items():
        path=out/old;path.parent.mkdir(parents=True,exist_ok=True);dest=os.path.relpath(out/target,path.parent)
        if old in retired_references:
            write_reference_redirect(out, path, migrations[old], ('en', 'zh'))
            continue
        extra='<script>try{if(localStorage.getItem("ggchord-language")==="zh")location.replace("zh/index.html");else location.replace("en/index.html")}catch(e){location.replace("en/index.html")}</script>' if old=='index.html' else '<script>location.replace('+json.dumps(dest)+'+('+json.dumps('' if '#' in dest else '#')+'===""?"":location.hash))</script>'+f'<noscript><meta http-equiv="refresh" content="0;url={dest}"></noscript>'
        path.write_text(f'<!doctype html><html lang="en"><head><meta charset="utf-8"><title>ggchord</title>{extra}</head><body><a href="{dest}">English</a> · <a href="{os.path.relpath(out/"zh/index.html",path.parent)}">现代汉语</a></body></html>')
    (out/'404.html').write_text('<!doctype html><html lang="en"><meta charset="utf-8"><title>Page not found / 未找到页面</title><h1>Page not found / 未找到页面</h1><p><a href="en/index.html">English home</a> · <a href="zh/index.html">现代汉语首页</a></p></html>')
    routes['404.html']='404.html'
    retired=[]
    for rel in json.loads((WEB/'historical-pages.json').read_text()):
        if rel in routes:continue
        path=out/rel;path.parent.mkdir(parents=True,exist_ok=True)
        if rel.startswith('reference/'):
            write_reference_redirect(out, path, 'migration.html#api', ('en', 'zh'))
            retired.append(rel)
            continue
        en=os.path.relpath(out/'en/reference/index.html',path.parent);zh=os.path.relpath(out/'zh/reference/index.html',path.parent)
        path.write_text(f'<!doctype html><html lang="en"><head><meta charset="utf-8"><title>Historical documentation</title></head><body><h1>Historical documentation / 历史文档</h1><p>This historical URL has no exact current equivalent. 此旧地址没有一一对应的当前页面。</p><a href="{en}">Current reference</a> · <a href="{zh}">现代汉语参考</a></body></html>')
        retired.append(rel)
    for name,data in [('legacy-routes',routes),('retired-routes',retired)]:
        (out/(name+'.json')).write_text(json.dumps(data,ensure_ascii=False,indent=2)+'\n')
    files = list(public_files(p for base in [WEB, ROOT/'R', ROOT/'man', ROOT/'vignettes']
                              for p in base.rglob('*')))
    files += list(public_files((ROOT/'tools').glob('*')))
    files += list(public_files((ROOT/'tools/site-audit').glob('*.py')))
    files += list(public_files((ROOT/'tools/site-audit').glob('*.R')))
    files += [ROOT/name for name in render_snapshot]
    files += inputs + sorted((ROOT/'data').glob('*.rda'))
    files += [ROOT/p for p in ['DESCRIPTION','NAMESPACE','NEWS.md','README.md','README-Hans.md','_pkgdown.yml','.github/workflows/documentation.yaml']]
    manifest=dict(version=re.search(r'^Version: (.+)$',(ROOT/'DESCRIPTION').read_text(),re.M)[1],api_inventory='current NAMESPACE, native facets and paired reference manual; reference-output.json records evaluated examples',generator='pkgdown + paired Markdown + shared static assets',
        commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),
        dirty=bool(subprocess.check_output(['git','status','--porcelain'],cwd=ROOT,text=True)),
        deployment='prepared for authorized deployment; builder does not deploy' if args.publication else 'local preview; not deployed',
        source_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in files})
    manifest.update(metadata)
    if manifest.get('install_commit') and (manifest['dirty'] or manifest['commit'] != manifest['install_commit']):
        raise RuntimeError('Source changed after stamping the installation command')
    assert_render_source_snapshot(render_snapshot, input_hashes)
    (out/'source-snapshot.json').write_text(json.dumps(dict(
        status='verified unchanged across rendering and finalization',
        render_inputs=render_snapshot,archive_inputs=input_hashes),indent=2)+'\n')
    (out/'build-manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n')
    (out/'page-content.json').unlink()
    print(f'Built {len(PAGES)} paired entries with pkgdown and {len(topics)} reference topics; reference examples evaluated; no deployment or vignette execution.')

if __name__=='__main__':main()
