"""Use the reviewed Han text only for R comment tokens in displayed source."""
import json
import re
from functools import lru_cache

from . import ROOT

# R strings (including raw strings) and backtick names can contain literal #.
R_TOKEN = re.compile(r'''[rR](?P<q>["'])(?P<d>-*)(?:\(.*?\)|\[.*?\]|\{.*?\})(?P=d)(?P=q)|"(?:\\.|[^"\\])*"|'(?:\\.|[^'\\])*'|`(?:\\.|[^`\\])*`|(?P<comment>\#[^\n]*)''', re.S)


@lru_cache(maxsize=1)
def comment_translations():
    return json.loads((ROOT/'website/r-comments-zh.json').read_text())


def localize_r(source, lang):
    if lang == 'en' or '#' not in source:
        return source
    translations = comment_translations()

    def comment(match):
        if match['comment'] is None:
            return match[0]
        prefix, content, trailing = re.fullmatch(r'(#+[ \t]*)(.*?)([ \t]*)', match[0]).groups()
        if not content:
            return match[0]
        if content not in translations:
            raise ValueError(f'R comment needs a reviewed Han translation: {content}')
        return prefix + translations[content] + trailing

    return R_TOKEN.sub(comment, source)
