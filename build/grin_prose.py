"""Turn GRIN-Global prose pedigrees into (main pedigree, definitions, sister-line links).

GRIN pedigrees are often written as sentences, e.g.

  "NC-Raleigh is an F5-derived selection from the cross of USDA breeding line N85-492 and USDA germplasm
   release N88-480. N85-492 was derived from N77-179 x 'Johnston'. N77-179 was selected from the cross of
   N70-1549 x N72-3213. ... D49-2491 was a sister line of 'Lee', developed from the cross of 'S-100' x 'CNS'."

  "Selection from F4 from V68-1034 x Essex V68-1034 is from York x PI 71.506"

normalize() returns
  main  : the line's own pedigree in cross notation ("N85-492 x N88-480")
  defs  : {norm(name): pedigree text} for every intermediate line the text defines
  sibs  : {norm(name): sister-line name} for "X was a sister line of Y" without a cross (X gets Y's parents)
The returned strings still go through pedigree.parse().
"""
import re

from pedigree import norm

I = re.I
VERB = r"(?:is|was|were|are)"
# a name immediately followed by "is/was ... from" starts a new sentence even without a full stop
RUNON = re.compile(r"\s(?=(?:PI\s?\d+[A-Z]?|['\"]?[A-Z][\w\-.']{1,24}['\"]?)\s+(?:is|was)\s)")
OP = re.compile(r"\s[xX×]\s|/|\*\s*\(|\)\s*\*|[A-Za-z0-9]\*[A-Za-z(\d]")
SENT = re.compile(r"(?<=[a-z0-9'\")\]])\.\s+(?=[A-Z'\"(])")


def clean(t):
    t = t.replace("’", "'").replace("‘", "'").replace("“", '"').replace("”", '"').replace(" ", " ")
    t = re.sub(r"\b(?:USDA|ARS|USDA-ARS)(?:\s+|-)(?:breeding\s+line|germplasm(?:\s+(?:release|line))?|experimental\s+line|line)\s+", "", t, flags=I)
    t = re.sub(r"\b(?:breeding\s+line|germplasm\s+(?:line|release)|experimental\s+line|the\s+cultivar|cultivar|variety|parental\s+line)\s+", "", t, flags=I)
    t = re.sub(r"\bPI\s*(\d{2,3})\.(\d{3})\b", r"PI \1\2", t)            # PI 71.506 -> PI 71506
    t = re.sub(r"\bsel\.\s*", "selection ", t, flags=I)
    return re.sub(r"\s+", " ", t).strip()


LEAD = [
    r"^(?:an?|the)\s+",
    r"^(?:F|BC\d*F)(?:1[0-2]|[1-9])(?::\d+)?(?!\d|-\d)(?:-derived|\s+derived)?(?:\s+(?:line|plant|selection|bulk|population|progeny|row))?\s+",
    r"^(?:single[- ]plant|plant|pure[- ]?line|line|individual|natural|farmer'?s)\s+",
    r"^(?:selection|selected|derived|developed|reselection|reselected|isolated|segregant|segregating|variant|mutant|off-?type|rogue|outcross(?:ed)?|composite|bulk)s?\s+",
    r"^(?:out\s+of|from|of|in|within|found\s+in)\s+",
    r"^(?:the\s+)?(?:single\s+|three-way\s+|double\s+|backcross\s+)?(?:cross(?:es)?|hybrid|population|mating)(?:\s+(?:of|between|from))?\s+",
]


def strip_lead(t):
    """remove 'an F5-derived selection from the cross of' style lead-ins; report whether a 'cross of' was seen"""
    crossed, prev = False, None
    while prev != t:
        prev = t
        for p in LEAD:
            m = re.match(p, t, flags=I)
            if m:
                if re.search(r"cross|hybrid|mating|population", m.group(0), flags=I):
                    crossed = True
                t = t[m.end():]
    return t.strip(), crossed


def and_to_x(t):
    """top-level ' and ' between two parents -> ' x ' (only outside brackets)"""
    out, depth, i = [], 0, 0
    while i < len(t):
        ch = t[i]
        depth += ch in "([{"
        depth -= ch in ")]}"
        if depth == 0 and t[i:i + 5].lower() == " and ":
            out.append(" x ")
            i += 5
            continue
        out.append(ch)
        i += 1
    return "".join(out)


def tidy(body, crossed):
    body = re.split(r",\s+(?:an?|which|the|and\s+(?:was|is)|selected|released|developed|derived|it)\b|;\s|\s+(?:in|at|during)\s+(?:19|20)\d\d\b|\s+\((?:USDA|see)\b|\s+(?:is|was|were)\s|\s+(?:made|grown|conducted|composited|tested)\s+(?:at|in|by|during)|\s+by\s+(?=[A-Z])|\s+which\s|\s+(?:the|a)\s+(?:female|male|maternal|paternal)\s+parent\b", body, maxsplit=1, flags=I)[0]
    body = re.sub(r"\s+treated\s+with.*$", "", body, flags=I)
    body = re.sub(r"^(?:19|20)\d\d\s+", "", body)
    body = re.sub(r"\s+(?:foundation|breeder|certified|registered)?\s*seed\b.*$", "", body, flags=I)
    body = body.strip(" .,;:")
    m = re.match(r"^(.+?)\s+\1$", body)                     # "PI 80476 PI 80476" -> "PI 80476"
    if m:
        body = m.group(1)
    if crossed or re.search(r"\bcross\b", body, flags=I):
        body = and_to_x(body)
    return body


def extract(s):
    """the parental expression inside a descriptive phrase"""
    m = OP.search(s)
    y = re.search(r"\b(?:from|of)\s+(.+?)\s+in\s+(?:19|20)\d\d\b", s[:m.start()] if m else s, flags=I)
    if y:  # "Selected from 'X' in 1967 ..." : the source is X, whatever follows describes X
        b, crossed = strip_lead(y.group(1))
        return tidy(b, crossed)
    if m:  # a cross: keep what follows the last 'from/of/in' before the first cross operator
        cuts = list(re.finditer(r"\b(?:from|of|in)\s+", s[:m.start()], flags=I))
        crossed = bool(re.search(r"\bcross", s, flags=I))
        if cuts:
            s = s[cuts[-1].end():]
        b, c2 = strip_lead(s)
        return tidy(b, crossed or c2)
    cuts = list(re.finditer(r"\b(?:from|of)\s+", s, flags=I)) or list(re.finditer(r"\bin\s+", s, flags=I))
    if cuts:
        s = s[cuts[-1].end():]
    b, crossed = strip_lead(s)
    return tidy(b, crossed)


def body_of(rest):
    """text after the verb: return the parental expression"""
    m = re.search(r"(?:the\s+)?(?:single\s+|three-way\s+|double\s+|backcross\s+)?(?:cross(?:es)?|hybrid|mating)\s+(?:of|between)\s+(.+)$", rest, flags=I)
    if m:
        return tidy(m.group(1), True)
    if re.search(r"\b(?:from|of|out\s+of)\s", rest, flags=I):
        return extract(rest)
    return ""


def normalize(ped, self_names=()):
    t = clean(ped)
    if not t:
        return "", {}, {}
    # "Prohio: A X B, A: C x D, C: ..." lists of name: pedigree
    if re.match(r"^['\"]?[\w\-.' ]{2,30}['\"]?:\s", t):
        parts = re.split(r"[,;.]\s+(?=['\"]?[\w\-.' ]{2,30}['\"]?:\s)", t)
        selfs = {norm(x) for x in self_names if x}
        main, defs = "", {}
        for k, part in enumerate(parts):
            nm, _, body = part.partition(":")
            body = tidy(body.strip(), True)
            if k == 0 or norm(nm) in selfs:
                main = main or body
            else:
                defs.setdefault(norm(nm), body)
        return main, defs, {}
    t = RUNON.sub(". ", t)
    t = re.sub(r"\.(?:\s*\.)+\s", ". ", t)
    sents = [s.strip(" .") for s in SENT.split(t) if s.strip(" .")]
    selfs = {norm(x) for x in self_names if x}
    main, defs, sibs = "", {}, {}
    for k, s in enumerate(sents):
        if re.match(r"^(?:the\s+)?(?:paternal|maternal|male|female)\s+parent|^the\s+parents\s+of|^(?:it|this)\s+(?:line\s+)?(?:has|was\s+released|is\s+(?:resistant|susceptible|adapted))", s, flags=I):
            continue
        m = re.match(r"^(?P<subj>['\"]?[\w\-.' ]{1,40}?['\"]?)\s+" + VERB + r"\s+(?P<rest>.+)$", s, flags=I)
        if m and re.search(r"\b(?:from|of|cross)\b", m.group("rest"), flags=I) and not re.search(r"\b(?:from|of|selected|selection|derived|x|by|and|with|in)\b|/", m.group("subj"), flags=I):
            subj = m.group("subj").strip("'\" ")
            rest = m.group("rest")
            is_self = norm(subj) in selfs or subj.lower() in ("it", "this line", "this cultivar") or (k == 0 and not main)
            sib = re.match(r"^(?:an?\s+)?(?:sister\s+line|sib|sibling)\s+(?:line\s+)?(?:of|to)\s+['\"]?([\w\-. ]+?)['\"]?(?:[,.]|$)", rest, flags=I)
            body = body_of(rest)
            if sib and not re.search(r"\b(?:cross|hybrid|mating|derived|developed|selected)\b", rest, flags=I):
                body = ""
            if not body and sib:
                if not is_self:
                    sibs[norm(subj)] = sib.group(1).strip()
                continue
            if not body:
                continue
            if is_self and not main:
                main = body
            elif not is_self:
                defs.setdefault(norm(subj), body)
            continue
        if k == 0 and not main:  # a bare pedigree, or a lead-in such as "Selection from F4 from A x B"
            main = extract(s)
    return main, defs, sibs


if __name__ == "__main__":
    for txt, nm in [
        ("NC-Raleigh is an F5-derived selection from the cross of USDA breeding line N85-492 and USDA germplasm release N88-480. N85-492 was derived from N77-179 x 'Johnston'. N77-179 was selected from the cross of N70-1549 x N72-3213. D49-2491 was a sister line of 'Lee', developed from the cross of 'S-100' x 'CNS'. D64-2451 was a sister line of 'Ransom'. The paternal parent of NC-Raleigh was N88-480, an F3 derived breeding line.", "NC-Raleigh"),
        ("Selection from F4 from V68-1034 x Essex V68-1034 is from York x PI 71.506", "Hutcheson"),
        ("Williams treated with EMS, nitrosoguanidine, and X-rays", "x"),
        ("Semi-sterile plant found in Harosoy", "x"),
        ("Hark/Soysota", "Fred"),
        ("N77-179 x Johnston", "Holladay"),
    ]:
        print(nm, "->", normalize(txt, [nm]))
