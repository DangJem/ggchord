"""Shared bilingual presentation components; no scientific data transformations."""
import html
import json
from functools import lru_cache
from . import ROOT


@lru_cache(maxsize=1)
def manual_figures():
    return {r['id']: r for r in json.loads((ROOT / 'website/manual-figures.json').read_text())}


def flagship_links(module, lang):
    section_map = json.loads((ROOT / 'website/manual-sections.json').read_text())
    sections = [s for group in section_map.values() for s in group if s.get('flagships') or s.get('flagship_catalog')]
    pages = {p['slug']: p for p in json.loads((ROOT / 'website/pages.json').read_text())}
    selected = [s for s in sections if module == 'all' or module == s['pages'][0]]
    if not selected:
        raise ValueError(f'No flagship directory for {module}')
    groups = []
    for section in selected:
        catalog = section.get('flagship_catalog')
        keys = list(section.get('flagships', []))
        if not keys and not catalog:
            continue
        if catalog:
            keys = [key for key in keys if pages[key].get('parent') != catalog] + [catalog]
        links = ''.join(
            f'<li><a href="{html.escape(pages[key]["canonical_path"], quote=True)}">'
            f'{html.escape(pages[key]["title"][lang])}</a></li>' for key in keys
        )
        label = f'<strong>{html.escape(section["title"][lang])}</strong>' if module == 'all' else ''
        groups.append(f'<div data-flagship-module="{section["pages"][0]}">{label}<ul>{links}</ul></div>')
    return '<div class="flagship-guide">' + ''.join(groups) + '</div>'

def manual_home(lang, base):
    from .handbook import case_figure

    content = json.loads((ROOT / 'website/home.json').read_text())
    previews = {row['id']: row for row in json.loads((ROOT / 'website/home-previews.json').read_text())}
    complete_figures = manual_figures()
    escape = html.escape
    case_label = content['figure_labels']['case'][lang]
    full_label = content['figure_labels']['full'][lang]
    tab_labels = content.get('tab_labels', {})

    def case_link(case, title):
        label = escape(f"{title} · {case_label}", quote=True)
        return f'<a class="home-case" href="{escape(case)}" aria-label="{label}">{escape(title)}</a>'

    def picture(key, *, show_caption=False, panel_id=None, hidden=False):
        row = previews[key]
        case = complete_figures[row['full']]['page']
        complete = case_figure(case.removesuffix('.html'), row.get('full_example'))
        title = content['figure_titles'][key][lang]
        width = round(row['width'] * row['dpi'])
        height = round(row['height'] * row['dpi'])
        left, top, right, bottom = row['preview_box']
        w, h = right - left, bottom - top
        viewport = (f'--art-ratio:{w/h:.8f};--art-width:{100*width/w:.6f}%;'
                    f'--art-left:{-100*left/w:.6f}%;--art-top:{-100*top/h:.6f}%')
        caption = f'<figcaption>{case_link(case, title)}</figcaption>' if show_caption else ''
        label = escape(f"{full_label} ({title})", quote=True)
        attrs = ''
        if panel_id:
            attrs = f' id="{escape(panel_id)}" role="tabpanel" data-home-panel="{escape(key)}" data-case-url="{escape(case)}"'
            if hidden:
                attrs += ' hidden'
        return (
            f'<figure class="home-preview"{attrs}>{caption}'
            f'<a class="figure-link" href="{base}/handbook/{complete}.png" data-code-url="{escape(case)}" '
            f'aria-label="{label}" title="{label}">'
            f'<span class="home-art-frame" style="{viewport}"><img src="{base}/{key}.png" alt="{escape(title)}" '
            f'width="{width}" height="{height}" loading="eager" decoding="async"></span>'
            '<span class="home-enlarge" aria-hidden="true">⤢</span></a></figure>'
        )

    cards = []
    for module in content['modules']:
        title = module['title'][lang]
        purpose = escape(module.get('purpose', {}).get(lang, ''))
        slug = escape(module['slug'])
        keys = module['figures']
        tabbed = module.get('mode') == 'tabs' and len(keys) > 1
        first_case = complete_figures[previews[keys[0]]['full']]['page']
        badge = f'<span class="home-card-coord">{escape(module["coord"])}</span>' if module.get('coord') else ''
        if tabbed:
            heading = case_link(first_case, title)
            buttons = []
            panels = []
            for idx, key in enumerate(keys):
                pid = f'home-panel-{slug}-{idx}'
                tlabel = tab_labels.get(key, content['figure_titles'][key])[lang]
                selected = 'true' if idx == 0 else 'false'
                buttons.append(
                    f'<button type="button" class="home-tab" role="tab" aria-selected="{selected}" '
                    f'aria-controls="{pid}" data-home-tab="{escape(key)}">{escape(tlabel)}</button>'
                )
                panels.append(picture(key, show_caption=False, panel_id=pid, hidden=(idx > 0)))
            tabs_html = f'<div class="home-card-tabs" role="tablist" aria-label="{escape(title)}">{"".join(buttons)}</div>'
            art = ''.join(panels)
            art_class = 'home-module-art'
            header_html = f'<div class="home-card-header"><div class="home-card-title-group"><h2 id="home-{slug}">{heading}</h2>{tabs_html}</div>{badge}</div>'
        else:
            heading = escape(title) if len(keys) > 1 else case_link(first_case, title)
            art = ''.join(picture(key, show_caption=(len(keys) > 1)) for key in keys)
            art_class = 'home-module-art'
            header_html = f'<div class="home-card-header"><h2 id="home-{slug}">{heading}</h2>{badge}</div>'
        purpose_html = f'<p class="home-purpose">{purpose}</p>' if purpose else ''
        cards.append(
            f'<section class="home-module" data-module="{slug}" aria-labelledby="home-{slug}">'
            f'{header_html}{purpose_html}'
            f'<div class="{art_class}">{art}</div></section>'
        )

    hero = content['hero']
    actions = ''.join(
        f'<a class="{style}" href="{escape(action["url"])}">{escape(action["label"][lang])}</a>'
        for action, style in zip(hero['actions'], ('primary-action', 'secondary-action'))
    )
    top_row = ''.join(cards[:4])
    bottom_row = ''.join(cards[4:])
    return (
        f'<div class="home-shell"><section class="home-introduction">'
        f'<div class="home-brand-copy"><h1>{escape(hero["title"][lang])}</h1>'
        f'<p class="home-description">{escape(hero["description"][lang])}</p></div>'
        f'<div class="home-actions">{actions}</div></section>'
        f'<div class="home-capabilities home-dashboard" id="modules">'
        f'<div class="home-row-top">{top_row}</div>'
        f'<div class="home-row-bottom">{bottom_row}</div></div></div>'
    )
