"""Pedigree string parsing and name resolution for GRIN soybean pedigrees.

A pedigree is parsed into a tree of Cross / Name nodes. `cover()` returns the set of genotyped
ancestors that together account for every branch of the tree (expanding un-genotyped
intermediate lines through inline parentheticals or "X is from Y" sentences), or None if some
branch bottoms out in an un-genotyped line.
"""
import re
from dataclasses import dataclass, field


def norm(name):
    """Normalisation key for matching line/cultivar names."""
    s = name.upper().replace("'", "").replace('"', "")
    s = re.sub(r"\bCV\.?\s*", "", s)
    s = re.sub(r",.*$", "", s)  # 'L62-1251,Dt2' -> L62-1251
    return re.sub(r"[^A-Z0-9]", "", s)


@dataclass
class Name:
    name: str
    aliases: list = field(default_factory=list)
    expansion: object = None
    bc: int = 1  # backcross dose marker (n in A(n) or A*n)


@dataclass
class Cross:
    parts: list
    kind: str = "x"


SEL_PAT = re.compile(
    r"^(?:an?\s+)?(?:F\d+[- ]?(?:derived\s+)?|BC\d+F\d+[- ]?(?:derived\s+)?)?\s*"
    r"(?:(?:single[- ]plant |plant |pure[- ]?line |line |rogue |off-?type |natural )?(?:selection|selected|reselection|reselected|rogue selected)"
    r"(?:\s+(?:out\s+)?(?:of|from|in))?(?:\s+the\s+cross)?|derived from(?: the cross)?|from(?: the cross)?|(?:natural )?mutant (?:of|in|from)|mutation (?:of|in|from)|"
    r"(?:a\s+)?(?:gamma|x-ray|ems|irradiat\w*|induced)\b[^,]*?\b(?:of|from|in))\s+",
    re.I,
)
SINGLE_SOURCE = re.compile(r"(selection|selected|reselect|rogue|off-?type|mutant|mutation|irradiat|gamma|ems\b|x-ray|induced)", re.I)


def classify_text(txt):
    t = txt.strip()
    low = t.lower()
    if not t:
        return "none"
    if re.search(r"\b(composite|bulk|blend|mixture)\b", low):
        return "composite"
    if re.search(r"mutant|mutation|irradiat|gamma|\bems\b|x-ray|induced", low):
        return "mutant"
    if re.search(r"rogue|off-?type", low):
        return "rogue"
    has_cross = bool(re.search(r"(\sx\s|×|/|\*\s*\(|\)\s*\*|[A-Za-z0-9]\*[A-Za-z(])", t, re.I))
    if re.search(r"select|reselect", low) and not has_cross:
        return "selection"
    if has_cross:
        return "cross"
    return "other"


CROSS_TOKEN = re.compile(r"(/\d+/|//|/|\s[xX]\s|×|\*(?=\s*[A-Za-z(\[]))")


def _strip_outer(s):
    s = s.strip().strip(".;, ")
    while s.startswith(("(", "[")) and _match_close(s, 0) == len(s) - 1:
        s = s[1:-1].strip()
    return s


def _match_close(s, i):
    depth = 0
    for j in range(i, len(s)):
        if s[j] in "([":
            depth += 1
        elif s[j] in ")]":
            depth -= 1
            if depth == 0:
                return j
    return -1


def _split_top(s):
    """Split s at depth-0 cross operators, choosing the highest Purdy level present."""
    ops = []
    depth = 0
    i = 0
    while i < len(s):
        c = s[i]
        if c in "([":
            depth += 1
        elif c in ")]":
            depth -= 1
        elif depth == 0:
            m = CROSS_TOKEN.match(s, i)
            if m:
                tok = m.group(0)
                lvl = {"/": 1, "//": 2}.get(tok, None)
                if lvl is None:
                    lvl = int(tok[1:-1]) if tok.startswith("/") else 1
                ops.append((i, m.end(), lvl))
                i = m.end()
                continue
        i += 1
    if not ops:
        return None
    top = max(o[2] for o in ops)
    parts, last = [], 0
    for a, b, lvl in ops:
        if lvl == top:
            parts.append(s[last:a])
            last = b
    parts.append(s[last:])
    return [p for p in (x.strip() for x in parts) if p]


def parse(s, depth=0):
    s = _strip_outer(s)
    # '(Clark(6) x T204)ln' : gene symbol tagged onto a parenthesised cross
    s2 = re.sub(r"\)\s*[a-z][A-Za-z0-9\-]{0,6}$", ")", s)
    if s2 != s:
        s = _strip_outer(s2)
    if not s or depth > 25:
        return None
    parts = _split_top(s)
    if parts and len(parts) > 1:
        kids = [parse(p, depth + 1) for p in parts]
        return Cross([k for k in kids if k is not None])
    # single term: NAME [ (expansion|alias|bc) ]  or  (designation) NAME
    bc = 1
    m = re.search(r"(?:\*\s*(\d+)|\((\d+)\))\s*$", s)
    if m:
        bc = int(m.group(1) or m.group(2))
        s = s[: m.start()].strip()
    m = re.match(r"^\s*\*?\s*(\d+)\s*\*\s*(.+)$", s)  # 4*Williams
    if m:
        bc, s = int(m.group(1)), m.group(2)
    aliases, expansion = [], None
    # leading Purdy designation "(N64-2451)Roanoke" -> alias of what follows is NOT right; it names
    # the cross result.  Treat "(DESIG) A" as alias DESIG for name A only if A has no operator.
    m = re.match(r"^\(([^()]*)\)\s*(.+)$", s)
    if m and not CROSS_TOKEN.search(m.group(1)):
        aliases.append(m.group(1).strip())
        s = m.group(2).strip()
    while True:
        m = re.search(r"[\(\[]([^()\[\]]*(?:[\(\[][^()\[\]]*[\)\]][^()\[\]]*)*)[\)\]]\s*$", s)
        if not m or m.start() == 0:
            break
        inner = m.group(1).strip()
        s = s[: m.start()].strip()
        if re.fullmatch(r"\d+", inner):
            bc = int(inner)
        elif _split_top(inner):
            expansion = parse(inner, depth + 1)
        elif inner:
            aliases.append(inner)
    s = s.strip(" .,;")
    if not s:
        return expansion
    if len(s) > 60:
        return None
    return Name(s, aliases, expansion, bc)


def split_definitions(txt):
    """Return (main_pedigree_text, {norm(name): definition_text})."""
    t = re.sub(r"\s+", " ", txt).strip()
    defs = {}
    # "X is from A x B", "X is a selection from ...", "X = A x B"
    pat = re.compile(r"([A-Za-z0-9][\w\-\. ']{0,30}?)\s+(?:is|was|were|are)\s+(?:an?\s+)?(?:F\d+\s+)?(?:selection\s+)?(?:derived\s+)?from\s+(?:the\s+cross\s+)?(.+?)(?=(?:\.\s|;|$|\s[A-Za-z0-9][\w\-\.']{0,20}\s+(?:is|was)\s+(?:an?\s+)?(?:selection\s+)?from))")
    first = None
    for m in pat.finditer(t):
        defs[norm(m.group(1))] = m.group(2).strip(" .")
        if first is None:
            first = m.start()
    main = t if first is None else t[:first]
    main = re.split(r"(?<![A-Z])\.\s+(?=[A-Z])", main)[0]
    return main.strip(" .;,"), defs


def strip_prefix(main):
    prev = None
    while prev != main:
        prev = main
        main = SEL_PAT.sub("", main, count=1).strip()
        main = re.sub(r"^(?:F\d+|BC\d+F\d+|BC\d+)\s+", "", main)
        main = re.sub(r"^(?:cross(?:\s+of)?|pedigree:?)\s+", "", main, flags=re.I)
    main = re.sub(r"\s+by\s+[A-Z][^,]*(,.*)?$", "", main)  # '... by H.J. Anderson, Calamus...'
    main = re.sub(r"\s+(?:in|at)\s+\d{4}.*$", "", main)
    if re.match(r"^(similar|similiar|same as|like)\b", main, re.I):
        return ""
    # single-source descriptions without a cross: keep the source after the last from/of/in
    if not _split_top(main) and SINGLE_SOURCE.search(main):
        m = re.search(r".*\b(?:from|of|in)\s+(.+)$", main, re.I)
        if m:
            main = m.group(1)
    return main.strip(" .;,'\"")


def names_in(node):
    if node is None:
        return []
    if isinstance(node, Name):
        return [node] + names_in(node.expansion)
    out = []
    for p in node.parts:
        out += names_in(p)
    return out


def cover(node, resolve, defs, depth=0, _seen=None):
    """Return list of ancestor groups (each a tuple of alternative sample ids) or None."""
    if node is None or depth > 20:
        return None
    if isinstance(node, Cross):
        out = []
        for p in node.parts:
            c = cover(p, resolve, defs, depth + 1, _seen)
            if c is None:
                return None
            out += c
        return out
    hits = resolve(node.name)
    for a in node.aliases:
        if not hits:
            hits = resolve(a)
    if hits:
        return [tuple(hits)]
    if node.expansion is not None:
        return cover(node.expansion, resolve, defs, depth + 1, _seen)
    k = norm(node.name)
    if k in defs:
        sub = parse(strip_prefix(defs[k]))
        return cover(sub, resolve, defs, depth + 1, _seen)
    return None


def top_parents(node):
    """Immediate parental terms of the top cross (list of nodes)."""
    if isinstance(node, Cross):
        return node.parts
    return [node]
