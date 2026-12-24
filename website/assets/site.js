/* Progressive static documentation UI. Bootstrap/pkgdown owns theme selection. */
(() => {
  'use strict';
  const zh = document.documentElement.lang.startsWith('zh');
  const language = document.querySelector('.language-control');
  const otherLanguage = document.querySelector('#site-language');
  if (otherLanguage) {
    const base=otherLanguage.href.split('#')[0];
    const sync=()=>{otherLanguage.href=base+location.hash;}; sync();addEventListener('hashchange',sync);
  }
  language?.querySelectorAll('a[data-language]').forEach(a=>a.addEventListener('click',()=>{
    try {localStorage.setItem('ggchord-language',a.dataset.language);} catch (_) { /* optional preference */ }
  }));
  document.addEventListener('click',e=>{if(language&&!language.contains(e.target))language.open=false;});
  language?.addEventListener('keydown',e=>{if(e.key==='Escape'){language.open=false;language.querySelector('summary').focus();}});
  language?.addEventListener('focusout', e => { if (!language.contains(e.relatedTarget)) language.open = false; });
  const header=document.querySelector('.navbar');
  if(header&&'ResizeObserver'in window)new ResizeObserver(entries=>{document.documentElement.style.setProperty('--header-height',Math.ceil(entries[0].target.getBoundingClientRect().height)+'px');}).observe(header);
  const navItems = [...document.querySelectorAll('.site-nav-item')];
  function fitMenu(item) {
    const menu = item.querySelector('.site-nav-menu');
    if (getComputedStyle(menu).position !== 'absolute') return;
    const rect = item.getBoundingClientRect();
    const viewport = document.documentElement.clientWidth;
    const centered = rect.left + (rect.width - menu.offsetWidth) / 2;
    const left = Math.max(16, Math.min(centered, viewport - menu.offsetWidth - 16));
    menu.style.setProperty('--menu-left', (left - rect.left) + 'px');
    menu.style.setProperty('--menu-height', Math.max(0, innerHeight - rect.bottom - 12) + 'px');
  }
  function closeMenus(except) {
    for (const item of navItems) {
      if (item === except) continue;
      item.classList.remove('is-open', 'is-pinned');
      item.querySelector('.site-nav-toggle')?.setAttribute('aria-expanded', 'false');
    }
  }
  for (const item of navItems) {
    const button = item.querySelector('.site-nav-toggle');
    if (!button) continue;
    function openMenu(pin) {
      closeMenus(item);
      if (language) language.open = false;
      item.classList.add('is-open');
      if (pin) item.classList.add('is-pinned');
      button.setAttribute('aria-expanded', 'true');
      fitMenu(item);
    }
    button.addEventListener('click', () => {
      if (item.classList.contains('is-pinned')) closeMenus();
      else openMenu(true);
    });
    item.addEventListener('pointerenter', e => {
      if (e.pointerType !== 'mouse' || language?.open) return;
      const activePanel = header.querySelector('.site-nav-menu :focus, .search-panel:not([hidden]), .site-nav-tools .dropdown-menu.show');
      if (!activePanel) openMenu(false);
    });
    item.addEventListener('pointerleave', e => {
      if (e.pointerType === 'mouse' && !item.classList.contains('is-pinned') && !item.contains(document.activeElement)) closeMenus();
    });
    item.addEventListener('focusout', e => {
      if (item.classList.contains('is-open') && !item.contains(e.relatedTarget)) closeMenus();
    });
    item.addEventListener('keydown', e => {
      if (e.key === 'Escape' && item.classList.contains('is-open')) {
        e.preventDefault(); closeMenus(); button.focus(); return;
      }
      if (!['ArrowDown', 'ArrowUp', 'Home', 'End'].includes(e.key)) return;
      if (!item.querySelector('.site-nav-menu')?.contains(e.target) && !['ArrowDown', 'ArrowUp'].includes(e.key)) return;
      e.preventDefault();
      openMenu(true);
      const links = [...item.querySelectorAll('.site-nav-menu a, .site-nav-menu summary')].filter(node => node.getClientRects().length);
      const i = links.indexOf(e.target);
      let next;
      if (e.key === 'Home') next = 0;
      else if (e.key === 'End' || (i < 0 && e.key === 'ArrowUp')) next = links.length - 1;
      else next = (i + (e.key === 'ArrowDown' ? 1 : -1) + links.length) % links.length;
      links[next]?.focus();
    });
  }
  addEventListener('resize', () => navItems.filter(item => item.classList.contains('is-open')).forEach(fitMenu));
  document.addEventListener('click', e => { if (!e.target.closest('.site-nav-item')) closeMenus(); });
  document.addEventListener('focusin', e => { if (!e.target.closest('.site-nav-item')) closeMenus(); });
  header?.querySelector('.navbar-collapse')?.addEventListener('hide.bs.collapse', () => {
    if (header.querySelector('.navbar-collapse').contains(document.activeElement)) header.querySelector('.navbar-toggler').focus();
    closeMenus();
  });
  // Inspect visible code text across syntax spans without changing clipboard text.
  const hexColour = /(?<![\w#./-])#(?:[\da-f]{8}|[\da-f]{6}|[\da-f]{4}|[\da-f]{3})(?![\w#/-])/gi;
  for (const block of document.querySelectorAll('pre')) {
    const matches = [...block.textContent.matchAll(hexColour)];
    if (!matches.length) continue;
    const walker = document.createTreeWalker(block, NodeFilter.SHOW_TEXT);
    const colours = [];
    let node = walker.nextNode();
    let offset = 0;
    for (const match of matches) {
      while (node && offset + node.length <= match.index) {
        offset += node.length;
        node = walker.nextNode();
      }
      if (node && !node.parentElement.closest('.colour-sample')) {
        colours.push({node, offset: match.index - offset, colour: match[0]});
      }
    }
    const range = document.createRange();
    for (const entry of colours.reverse()) {
      const swatch = document.createElement('span');
      swatch.className = 'code-colour-swatch';
      swatch.setAttribute('aria-hidden', 'true');
      swatch.style.setProperty('--code-colour', entry.colour);
      range.setStart(entry.node, entry.offset);
      range.collapse(true);
      range.insertNode(swatch);
    }
  }

  // Copy actions announce exactly which range was copied.
  const copy=async(button,text,label)=>{
    let ok=false;
    try {await navigator.clipboard.writeText(text);ok=true;} catch (_) {
      const area=document.createElement('textarea');area.value=text;area.readOnly=true;
      area.style.cssText='position:fixed;left:0;top:0;opacity:0';document.body.append(area);area.select();
      try {ok=document.execCommand('copy');} catch (_) { /* manual fallback */ } area.remove();button.focus();
    }
    button.textContent=ok?(zh?'已复制':'Copied'):(zh?'请选中代码并复制':'Select the code and copy');
    setTimeout(()=>{button.textContent=label;},2200);
  };
  document.querySelectorAll('.code-panel').forEach(panel=>{
    const code=panel.querySelector('pre code')||panel.querySelector('pre');if(!code)return;
    const button=document.createElement('button');button.type='button';button.className='copy-code';
    const family = panel.closest('.reference-example');
    const inputs = family ? [...family.querySelectorAll(':scope > .code-panel[data-code-kind="r"] pre code')] : [];
    const full = inputs.length > 1 && panel.dataset.codeKind === 'r' && code === inputs[0];
    const label = full ? (zh ? '复制完整示例' : 'Copy full example') :
      panel.dataset.codeKind === 'signature' ? (zh ? '复制调用格式' : 'Copy usage syntax') :
      panel.dataset.codeKind === 'output' ? (zh ? '复制输出' : 'Copy output') : (zh ? '复制代码' : 'Copy code');
    button.textContent=label;button.setAttribute('aria-live','polite');
    panel.querySelector('.code-toolbar').append(button);
    button.addEventListener('click', () => {
      const inputLines = [...code.querySelectorAll('span.r-in')];
      const text = inputLines.length ? inputLines.map(line => line.textContent).join('\n') : code.textContent;
      copy(button, full ? inputs.map(input => input.textContent).join('') : text, label);
    });
  });

  // The header input owns the local results and keeps focus during IME composition.
  const search = document.querySelector('.local-search');
  const panel = search?.querySelector('.search-panel');
  const shortcut = search?.querySelector('kbd');
  if (shortcut) shortcut.textContent = /Mac|iPhone|iPad/.test(navigator.platform) ? '⌘ K' : 'Ctrl K';
  const input=document.querySelector('#site-search'),results=document.querySelector('#site-results'),status=document.querySelector('#search-status');
  if (panel && input && results) {
    const labels=zh?{all:'全部',guide:'指南',function:'函数',parameter:'参数',task:'任务',tool:'查询工具',faq:'排错'}:{all:'All',guide:'Guides',function:'Functions',parameter:'Parameters',task:'Tasks',tool:'Tools',faq:'FAQ'};
    const indexURL=new URL(document.body.dataset.search,location.href);
    let records,loading,filter='all',selected=-1,items=[],invoker,revision=0;
    let composing=false;
    const tokens=q=>q.match(/\.\.\.|[a-z_][a-z0-9_.]*|[\p{Script=Han}]+/giu)?.flatMap(s=>/^[\p{Script=Han}]{3,}$/u.test(s)?(s.match(/.{1,2}/gu)||[]):[s])||[];
    const highlight=(element,value,terms)=>{
      const fragments=terms.filter(Boolean).map(t=>t.replace(/[.*+?^${}()|[\]\\]/g,'\\$&'));
      if(!fragments.length){element.textContent=value;return;}
      const re=new RegExp('('+fragments.join('|')+')','ig');
      value.split(re).forEach((part,i)=>{const node=i%2?document.createElement('mark'):document.createTextNode(part);if(i%2)node.textContent=part;element.append(node);});
    };
    const select=n=>{
      if(!items.length)return;selected=(n+items.length)%items.length;
      items.forEach((item,i)=>item.setAttribute('aria-selected',String(i===selected)));
      input.setAttribute('aria-activedescendant',items[selected].id);items[selected].scrollIntoView({block:'nearest'});
    };
    const render=async()=>{
      const request = ++revision;
      const query=input.value.trim().toLocaleLowerCase()
        .replace(/^(?:ggchord|ggplot2)::(?=[a-z])/, '')
        .replace(/^([a-z][\w.]*)\(\s*(\.\.\.|[a-z][\w.]*)\s*\)$/, '$1 $2');
      results.replaceChildren();items=[];selected=-1;input.removeAttribute('aria-activedescendant');
      if(!query){status.textContent=zh?'输入任务、函数或参数，例如「覆盖度」或 geom_feature。':'Search for a task, function or parameter, such as coverage or geom_feature.';return;}
      status.textContent=zh?'正在读取本地索引…':'Loading the local index…';
      try {
        loading ||= fetch(indexURL).then(r=>{if(!r.ok)throw Error('unavailable');return r.json();});records ||= await loading;
        if(request!==revision || panel.hidden)return;
        const terms=tokens(query);
        const ranked=records.filter(r=>filter==='all'||(r.kind||'guide')===filter).map(r=>{
          const title=r.title.toLocaleLowerCase(),keywords=(r.keywords||'').toLocaleLowerCase(),body=(r.text||'').toLocaleLowerCase();
          const exact=(r.queries||[]).some(q=>q.toLocaleLowerCase()===query);
          if(!exact&&(!terms.length||!terms.every(t=>(title+' '+keywords+' '+body).includes(t))))return null;
          let score=title===query?1000:title.includes(query)?150:0;
          score+=terms.reduce((n,t)=>n+(title.includes(t)?20:0)+(keywords.includes(t)?15:0),0);
          if(r.kind==='guide')score+=100;
          if(r.kind==='parameter')score-=40;
          if(r.kind==='function'&&query.includes('_')&&title.startsWith(query))score+=1800;
          if(r.kind==='parameter'&&title.split(' · ').at(-1)===query)score+=1200;
          if(exact)score+=2200;
          return {r,score};
        }).filter(Boolean).sort((a,b)=>b.score-a.score);
        const seenDestinations=new Set();
        const grouped=ranked.filter(({r})=>{
          if(seenDestinations.has(r.url))return false;
          seenDestinations.add(r.url);
          return true;
        });
        status.textContent=grouped.length?(zh?`${grouped.length} 项匹配，显示 ${Math.min(20,grouped.length)} 项`:`${grouped.length} matches; showing ${Math.min(20,grouped.length)}`):(zh?'没有找到结果。试试函数全名或另一个任务词。':'No results. Try a full function name or another task.');
        for(const {r} of grouped.slice(0,20)) {
          const li=document.createElement('li');li.setAttribute('role','presentation');
          const a=document.createElement('a');a.href=new URL(r.url,indexURL).href;a.id='search-result-'+items.length;a.setAttribute('role','option');a.tabIndex=-1;a.setAttribute('aria-selected','false');
          const kind=document.createElement('span');kind.className='search-kind';kind.textContent=labels[r.kind||'guide']+(r.section?' · '+r.section:'');
          const title=document.createElement('strong');highlight(title,r.title,terms);
          const excerpt=document.createElement('small');const text=(r.summary||r.text||'').replace(/\s+/g,' ');const pos=Math.max(0,text.toLocaleLowerCase().indexOf(terms.find(t=>text.toLocaleLowerCase().includes(t))||'')-45);highlight(excerpt,(pos?'…':'')+text.slice(pos,pos+180)+(text.length>pos+180?'…':''),terms);
          a.append(kind,title,excerpt);li.append(a);results.append(li);items.push(a);
        }
      } catch (_) {loading=undefined;if(request!==revision || panel.hidden)return;status.textContent=zh?'搜索暂不可用，请使用绘图指南。':'Search unavailable. Use the plotting guide.';}
    };
    const filters=panel.querySelector('.search-filters');
    Object.entries(labels).forEach(([key,label])=>{const b=document.createElement('button');b.type='button';b.textContent=label;b.setAttribute('aria-pressed',String(key===filter));filters.append(b);b.addEventListener('click',()=>{filter=key;[...filters.children].forEach(x=>x.setAttribute('aria-pressed',String(x===b)));render();});});
    function fitSearch() {
      const gutter = 16;
      const field = input.getBoundingClientRect();
      const viewport = document.documentElement.clientWidth;
      panel.style.setProperty('--search-max-width', Math.max(0, viewport - 2 * gutter) + 'px');
      const left = Math.max(gutter, Math.min(field.left, viewport - panel.offsetWidth - gutter));
      panel.style.setProperty('--search-left', (left - search.getBoundingClientRect().left) + 'px');
      panel.style.setProperty('--search-height', Math.max(0, innerHeight - field.bottom - gutter - 4) + 'px');
    }
    function openSearch() {
      if (!panel.hidden) return;
      closeMenus();
      if (language) language.open = false;
      panel.hidden = false;
      input.setAttribute('aria-expanded', 'true');
      fitSearch();
      render();
    }
    function closeSearch(restore) {
      if (panel.hidden) return;
      if (restore) (invoker?.isConnected ? invoker : input).focus();
      panel.hidden = true;
      ++revision;
      invoker = undefined;
      input.setAttribute('aria-expanded', 'false');
      input.removeAttribute('aria-activedescendant');
      items = [];
      selected = -1;
    }
    input.addEventListener('click', openSearch);
    input.addEventListener('compositionstart', () => { composing = true; });
    input.addEventListener('compositionend', () => {
      composing = false;
      if (panel.hidden) openSearch(); else render();
    });
    input.addEventListener('input', e => {
      if (composing || e.isComposing) return;
      if (panel.hidden) openSearch(); else render();
    });
    search.addEventListener('keydown', e => {
      if (composing || e.isComposing || e.keyCode === 229) return;
      if (e.key === 'Escape' && !panel.hidden) { e.preventDefault(); closeSearch(true); return; }
      if (e.target !== input) return;
      if (e.key === 'ArrowDown' || e.key === 'ArrowUp') {
        e.preventDefault(); openSearch();
        select(e.key === 'ArrowDown' ? selected + 1 : (selected < 0 ? items.length - 1 : selected - 1));
      } else if (e.key === 'Enter') {
        e.preventDefault();
        if (panel.hidden) openSearch();
        else if (items.length) items[Math.max(selected, 0)].click();
      }
    });
    panel.querySelector('.search-close').addEventListener('click', () => closeSearch(true));
    search.addEventListener('focusout', e => { if (!search.contains(e.relatedTarget)) closeSearch(false); });
    document.addEventListener('click', e => { if (!search.contains(e.target)) closeSearch(false); });
    addEventListener('resize', () => { if (!panel.hidden) fitSearch(); });
    document.addEventListener('keydown', e => {
      if (e.isComposing || e.keyCode === 229 || e.defaultPrevented || document.querySelector('dialog[open]')) return;
      const editable = /INPUT|TEXTAREA|SELECT/.test(e.target.tagName) || e.target.isContentEditable;
      if (((e.metaKey || e.ctrlKey) && e.key.toLowerCase() === 'k') || (!editable && e.key === '/')) {
        e.preventDefault();
        if (!search.contains(document.activeElement)) invoker = document.activeElement;
        input.focus(); openSearch();
      }
    });

  }
  const galleryControls = document.querySelector('.gallery-controls');
  if (galleryControls) {
    const groups = [...document.querySelectorAll('.gallery-family')];
    const family = galleryControls.querySelector('[name="family"]');
    const scope = galleryControls.querySelector('[name="scope"]');
    const status = galleryControls.querySelector('[role="status"]');
    function report() {
      const shown = groups.filter(group => !group.hidden).reduce((total, group) =>
        total + [...group.querySelectorAll('.gallery-card')].filter(card =>
          !card.hidden).length, 0);
      status.textContent = shown ? (zh ? `显示 ${shown} 张图` : `Showing ${shown} figures`) :
        (zh ? '此分类没有参数对照图。' : 'No parameter comparisons in this category.');
    }
    function apply() {
      groups.forEach(group => {
        const cards = [...group.querySelectorAll('.gallery-card')];
        cards.forEach(card => {
          card.hidden = scope.value !== 'all' && card.dataset[scope.value] !== 'true';
        });
        group.hidden = (family.value !== 'all' && group.dataset.family !== family.value) ||
          cards.every(card => card.hidden);
      });
      report();
    }
    function revealHash() {
      let id;
      try {id = decodeURIComponent(location.hash.slice(1));} catch (_) {return;}
      const target = document.getElementById(id);
      if (!target?.closest('.gallery-family')) return;
      family.value = 'all';
      scope.value = 'all';
      apply();
      target.scrollIntoView({block: 'start'});
    }
    galleryControls.hidden = false;
    galleryControls.addEventListener('change', apply);
    apply();
    revealHash();
    addEventListener('hashchange', revealHash);
  }
  // Native dialog isolates the background; full-resolution PNG pixels are unchanged.
  const figures=[...document.querySelectorAll('a.figure-link')];
  if(figures.length) {
    const viewer=document.createElement('dialog');viewer.className='figure-viewer';viewer.setAttribute('aria-labelledby','figure-viewer-title');
    viewer.innerHTML='<div class="figure-toolbar"><strong id="figure-viewer-title"></strong><button class="viewer-button figure-size" type="button"></button><a class="figure-original" target="_blank" rel="noopener"></a><a class="figure-source"></a><a class="figure-code"></a><button class="viewer-button figure-close" type="button"></button></div><div class="figure-canvas" tabindex="0"><img alt=""></div>';
    document.body.append(viewer);viewer.querySelector('.figure-canvas').setAttribute('role','region');viewer.querySelector('.figure-canvas').setAttribute('aria-label',zh?'科研图；原始大小下可用方向键、滚动或拖动查看':'Scientific figure; use arrow keys, scroll or drag at actual size');const canvas=viewer.querySelector('.figure-canvas'),image=canvas.querySelector('img'),size=viewer.querySelector('.figure-size'),close=viewer.querySelector('.figure-close'),original=viewer.querySelector('.figure-original'),source=viewer.querySelector('.figure-source'),codeLink=viewer.querySelector('.figure-code');let invoker,drag,previousOverflow;
    codeLink.textContent=zh?'对应代码':'View code';close.textContent=zh?'关闭':'Close';original.textContent=zh?'打开原始 PNG':'Open original PNG';source.textContent=zh?'来源与许可':'Sources and terms';source.href=new URL('../assets/ASSET-SOURCES.md',new URL(document.body.dataset.search,location.href)).href;
    const fit=()=>{viewer.classList.remove('native-size');size.textContent=zh?'原始大小':'Actual size';canvas.scrollTo(0,0);};
    size.addEventListener('click',()=>{const native=viewer.classList.toggle('native-size');size.textContent=native?(zh?'适应窗口':'Fit window'):(zh?'原始大小':'Actual size');});
    codeLink.addEventListener('click',()=>{
      const code = document.getElementById(codeLink.hash.slice(1));
      const fold = code?.closest('.example-code-fold');
      if (fold) fold.open = true;
      viewer.close();
    });close.addEventListener('click',()=>viewer.close());viewer.addEventListener('close',()=>{document.body.style.overflow=previousOverflow;invoker?.focus();});
    canvas.addEventListener('pointerdown',e=>{if(!viewer.classList.contains('native-size')||e.pointerType==='touch')return;drag={x:e.clientX,y:e.clientY,left:canvas.scrollLeft,top:canvas.scrollTop};canvas.setPointerCapture(e.pointerId);});
    canvas.addEventListener('pointermove',e=>{if(drag){canvas.scrollLeft=drag.left-e.clientX+drag.x;canvas.scrollTop=drag.top-e.clientY+drag.y;}});canvas.addEventListener('pointerup',()=>{drag=null;});
    figures.forEach(a=>a.addEventListener('click',e=>{if(e.metaKey||e.ctrlKey||e.shiftKey||e.altKey)return;e.preventDefault();invoker=a;image.src=a.href;image.alt=a.querySelector('img')?.alt||'';viewer.querySelector('strong').textContent=image.alt;original.href=a.href;codeLink.hidden=!a.dataset.codeUrl;if(a.dataset.codeUrl)codeLink.href=a.dataset.codeUrl;fit();previousOverflow=document.body.style.overflow;document.body.style.overflow='hidden';viewer.showModal();close.focus();}));
  }
  // Locate the current page within the open directory without moving the article.
  const chapterNav = document.querySelector('.chapter-nav');
  const currentChapterLink = chapterNav?.querySelector('a[aria-current="page"]');
  if (currentChapterLink) {
    const links = chapterNav.querySelector('.rail-links');
    const scroller = links.scrollHeight > links.clientHeight ? links : chapterNav;
    const offset = currentChapterLink.getBoundingClientRect().top - scroller.getBoundingClientRect().top;
    if (offset > scroller.clientHeight * .75) scroller.scrollTop += offset - scroller.clientHeight * .35;
  }

  const outline = [...document.querySelectorAll('.page-nav a')].map(link => ({
    link, heading: document.getElementById(decodeURIComponent(link.hash.slice(1)))
  })).filter(entry => entry.heading);
  if (outline.length) {
    let current, pending = false;
    function updateOutline() {
      pending = false;
      const threshold = (header?.getBoundingClientRect().bottom || 0) + 25;
      let active;
      for (const entry of outline) {
        if (!entry.heading.getClientRects().length) continue;
        if (!active || entry.heading.getBoundingClientRect().top <= threshold) active = entry;
        else break;
      }
      // A short last section may never reach the header before the page ends.
      if (Math.ceil(scrollY + innerHeight) >= document.documentElement.scrollHeight && scrollY > 0) {
        const visible = outline.filter(entry => entry.heading.getClientRects().length);
        active = visible.find(entry => entry.link.hash === location.hash &&
          entry.heading.getBoundingClientRect().top >= 0) || visible.at(-1);
      }
      if (active === current) return;
      current?.link.removeAttribute('aria-current');
      active?.link.setAttribute('aria-current', 'location');
      current = active;
    }
    function scheduleOutline() {
      if (!pending) { pending = true; requestAnimationFrame(updateOutline); }
    }
    addEventListener('scroll', scheduleOutline, {passive: true});
    addEventListener('resize', scheduleOutline);
    addEventListener('hashchange', scheduleOutline);
    if ('ResizeObserver' in window) new ResizeObserver(scheduleOutline).observe(document.querySelector('main'));
    updateOutline();
  }
  function openLinkedSection() {
    let id;
    try { id = decodeURIComponent(location.hash.slice(1)); } catch (_) { return; }
    const target = document.getElementById(id);
    const fold = target?.closest('.example-code-fold');
    if (fold && !fold.open) {
      fold.open = true;
      target.scrollIntoView({block: 'start'});
    }
  }
  openLinkedSection();
  addEventListener('hashchange', openLinkedSection);
})();

// Filter the reference index locally; the unfiltered lists work without JavaScript.
(() => {
  const input = document.getElementById('reference-filter');
  if (!input) return;
  input.closest('.reference-filter').hidden = false;
  const groups = [...document.querySelectorAll('.reference-group')];
  const count = document.getElementById('reference-filter-count');
  function filter() {
    const query = input.value.trim().toLocaleLowerCase();
    let total = 0;
    for (const group of groups) {
      const heading = group.querySelector('h2').textContent.toLocaleLowerCase();
      let matches = 0;
      for (const row of group.querySelectorAll('.reference-index-row')) {
        const section = row.closest('.reference-section');
        const subtitle = section?.querySelector('.reference-section-label').textContent.toLocaleLowerCase() || '';
        row.hidden = !heading.includes(query) && !subtitle.includes(query) && !row.textContent.toLocaleLowerCase().includes(query);
        if (!row.hidden) matches++;
      }
      for (const section of group.querySelectorAll('.reference-section')) {
        section.hidden = !section.querySelector('.reference-index-row:not([hidden])');
      }
      group.hidden = !matches;
      total += matches;
    }
    count.textContent = !query ? '' : document.documentElement.lang.startsWith('zh')
      ? '匹配 ' + total + ' 个主题' : total + (total === 1 ? ' matching topic' : ' matching topics');
  }
  input.addEventListener('input', filter);
  window.addEventListener('hashchange', () => {
    const target = document.getElementById(location.hash.slice(1));
    if (target?.closest('.reference-group') && target.closest('[hidden]')) {
      input.value = '';
      filter();
      target.scrollIntoView();
    }
  });
})();

// Some systems keep native overlay scrollbars hidden at rest even
// after applying scrollbar-color. Add a draggable thumb only on those systems.
(() => {
  if (!('ResizeObserver' in window) || !('IntersectionObserver' in window) ||
      matchMedia('(forced-colors:active)').matches) return;
  const probe = document.createElement('div');
  probe.style.cssText = 'position:fixed;top:-100px;width:40px;height:40px;overflow:scroll;visibility:hidden';
  document.body.append(probe);
  const overlay = probe.offsetWidth === probe.clientWidth;
  probe.remove();
  if (!overlay) return;

  const root = document.scrollingElement;
  const ports = [root, ...document.querySelectorAll(
    '.chapter-nav,.page-nav,.rail-links,main pre,.table-scroll,.data-output,.site-nav-menu,' +
    '.navbar-collapse,.search-panel,.search-results,.figure-canvas'
  )];
  const visible = new Set([root]);
  const thumbs = new Map();
  let frame = 0;
  function schedule() {
    if (!frame) frame = requestAnimationFrame(update);
  }
  function makeThumb(port, vertical) {
    const thumb = document.createElement('div');
    thumb.className = 'scroll-position-hint';
    thumb.setAttribute('aria-hidden', 'true');
    (port.closest('dialog,.site-nav-item,.navbar') || document.body).append(thumb);
    const axis = vertical ? 'clientY' : 'clientX';
    const position = vertical ? 'scrollTop' : 'scrollLeft';
    let drag;
    thumb.addEventListener('pointerdown', event => {
      if (event.button !== 0) return;
      event.preventDefault();
      drag = {start: event[axis], offset: port[position], ratio: thumb.scrollRatio};
      thumb.setPointerCapture(event.pointerId);
    });
    thumb.addEventListener('pointermove', event => {
      if (drag) port[position] = drag.offset + (event[axis] - drag.start) * drag.ratio;
    });
    thumb.addEventListener('lostpointercapture', () => { drag = null; });
    return thumb;
  }
  function update() {
    frame = 0;
    for (const port of visible) {
      const rect = port === root ? {top:0,left:0} : port.getBoundingClientRect();
      const style = getComputedStyle(port);
      const bars = thumbs.get(port) || {};
      thumbs.set(port,bars);
      for (const vertical of [true,false]) {
        const axis = vertical ? 'y' : 'x';
        const span = vertical ? port.clientHeight : port.clientWidth;
        const range = (vertical ? port.scrollHeight : port.scrollWidth) - span;
        const overflow = vertical ? style.overflowY : style.overflowX;
        if (range <= 0 || span <= 0 || (port !== root && !['auto','scroll'].includes(overflow))) {
          if (bars[axis]) bars[axis].hidden = true;
          continue;
        }
        const thumb = bars[axis] ||= makeThumb(port,vertical);
        const length = Math.min(span,Math.max(24,span * span / (span + range)));
        const offset = (vertical ? port.scrollTop : port.scrollLeft) / range * (span - length);
        thumb.scrollRatio = range / Math.max(1,span - length);
        const left = rect.left + port.clientLeft + (vertical ? port.clientWidth - 10 : offset);
        const top = rect.top + port.clientTop + (vertical ? offset : port.clientHeight - 10);
        thumb.hidden = false;
        thumb.style.cssText = 'left:'+left+'px;top:'+top+'px;width:'+(vertical?10:length)+
          'px;height:'+(vertical?length:10)+'px';
        thumb.classList.toggle('is-active',port !== root && port.matches(':hover,:focus-within'));
      }
    }
  }
  const visibility = new IntersectionObserver(entries => {
    for (const {target,isIntersecting} of entries) {
      if (isIntersecting) visible.add(target);
      else {
        visible.delete(target);
        for (const thumb of Object.values(thumbs.get(target) || {})) thumb.hidden = true;
      }
    }
    schedule();
  });
  const sizes = new ResizeObserver(schedule);
  for (const port of ports) {
    if (port !== root) visibility.observe(port);
    sizes.observe(port);
  }
  // Menus, examples and search results may change their overflow without
  // changing the outer dimensions of the scrollport.
  document.addEventListener('scroll',schedule,{capture:true,passive:true});
  for (const event of ['toggle','input','pointerover','pointerout','focusin','focusout','load'])
    document.addEventListener(event,schedule,true);
  addEventListener('resize',schedule);
  document.fonts?.ready.then(schedule);
  schedule();
})();

// Homepage tabbed dashboard cards (runs unconditionally regardless of scrollbar mode).
(() => {
  'use strict';
  for (const list of document.querySelectorAll('.home-card-tabs')) {
    const card = list.closest('.home-module');
    if (!card) continue;
    const tabs = [...list.querySelectorAll('[role=tab]')];
    const panels = [...card.querySelectorAll('[role=tabpanel]')];
    const link = card.querySelector('.home-card-header a.home-case');
    const activate = idx => {
      tabs.forEach((tab, i) => tab.setAttribute('aria-selected', i === idx ? 'true' : 'false'));
      panels.forEach((panel, i) => {
        panel.hidden = i !== idx;
        if (i === idx && link && panel.dataset.caseUrl) link.href = panel.dataset.caseUrl;
      });
    };
    tabs.forEach((tab, i) => {
      tab.addEventListener('click', e => {
        e.preventDefault();
        activate(i);
      });
      tab.addEventListener('keydown', e => {
        if (!['ArrowLeft', 'ArrowRight', 'Home', 'End'].includes(e.key)) return;
        e.preventDefault();
        const next = e.key === 'Home' ? 0 : e.key === 'End' ? tabs.length - 1 :
          (i + (e.key === 'ArrowRight' ? 1 : -1) + tabs.length) % tabs.length;
        activate(next);
        tabs[next].focus();
      });
    });
  }
})();
