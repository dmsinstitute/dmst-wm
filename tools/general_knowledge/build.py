"""General-knowledge batch for WM DMST: for each topic, the lead of its Wikipedia article (fixed revision, hashed) as an
observation, and Claude's statement of the principle as an informal hypothesis resting on it.

The quoted text is the article's wikitext with markup removed by `plain()` below (deterministic); every quote is checked
to occur in that text. OVERRIDE picks a different passage where the lead does not state the principle.
Usage: python build.py  (reads index.jsonl and the .wiki files here; writes records.jsonl and leads.tsv)"""
import json, re, sys
sys.path.insert(0, ".")
import topics

OVERRIDE = {}   # title -> substring of the passage to quote instead of the lead (start of the sentence)
try:
    from overrides import OVERRIDE
except ImportError:
    pass


def plain(raw):
    t = re.sub(r"<!--.*?-->", "", raw, flags=re.S)
    t = re.sub(r"<ref[^>]*/>", "", t)
    t = re.sub(r"<ref[^>]*>.*?</ref>", "", t, flags=re.S)
    keep1 = r"math|mvar|tmath|var|nowrap|nobr|em|strong|small|sic|abbr|vr|bigmath|overline|ital|i|serif|sub|sup|nobreak|wikt|not a typo"
    for _ in range(30):
        u = re.sub(r"\{\{(?:" + keep1 + r")\s*\|\s*(?:1=)?([^{}|]*)(?:\|[^{}]*)?\}\}", r"\1", t, flags=re.I)
        u = re.sub(r"\{\{(?:lang|Lang)\|[^{}|]*\|([^{}|]*)(?:\|[^{}]*)?\}\}", r"\1", u)
        u = re.sub(r"\{\{[^{}]*\}\}", "", u)
        u = re.sub(r"\{\|[^{}]*?\|\}", "", u, flags=re.S)          # tables
        if u == t:
            break
        t = u
    t = re.sub(r"^\[\[(?:File|Image):.*$", "", t, flags=re.M)
    t = re.sub(r"\[\[(?:Category|File|Image):[^\]]*\]\]", "", t)
    for _ in range(3):
        t = re.sub(r"\[\[([^|\]]*\|)?([^\]]*)\]\]", r"\2", t)
    t = re.sub(r"\[https?://\S+ ([^\]]*)\]", r"\1", t)
    t = re.sub(r"'{2,}", "", t)
    t = re.sub(r"<math[^>]*>(.*?)</math>", r"\1", t, flags=re.S)
    t = re.sub(r"</?[A-Za-z][^<>]*>", "", t)
    import html
    return html.unescape(t).replace("\u00a0", " ").replace("\u2009", " ")


def norm(t):
    return re.sub(r"\s+", " ", t).strip()


def sentences(par):
    return re.split(r"(?<=[.!?])\s+(?=[A-Z\"(])", par)


def lead(text):
    for par in re.split(r"\n\s*\n", text):
        p = norm(par)
        if len(p) < 80 or p[0] in "=|{[*#:;!" or p.lower().startswith(("for ", "see also")):
            continue
        out = ""
        for s in sentences(p):
            out = (out + " " + s).strip()
            if len(out) >= 250:
                break
        return out[:700]
    return None


def passage(text, start):
    t = norm(text)
    i = t.find(start)
    if i < 0:
        return None
    out = ""
    for s in sentences(t[i:]):
        out = (out + " " + s).strip()
        if len(out) >= 120:
            break
    return out[:700]


def main():
    idx = {}
    for line in open("index.jsonl"):
        idx.update(json.loads(line))
    recs, tsv, missing = [], [], []
    for domain, title, statement in topics.ALL:
        e = idx.get(title)
        if not e:
            missing.append(title)
            continue
        raw = open(e["file"].replace(".txt", ".wiki"), encoding="utf-8").read()
        text = plain(raw)
        q = passage(text, OVERRIDE[title]) if title in OVERRIDE else lead(text)
        if not q or q not in norm(text):
            missing.append(title + " (no quote)")
            continue
        rev = re.search(r"oldid=(\d+)", e["url"]).group(1)
        recs.append({"kind": "observation", "form": "informal",
                     "text": f'Wikipedia, "{e["title"]}" (revision {rev}), reads: "{q}"',
                     "link": e["url"], "link_sha256": e["sha256"]})
        recs.append({"kind": "hypothesis", "form": "informal", "text": statement, "from": [f"#{len(recs) - 1}"]})
        tsv.append(f"{domain}\t{title}\t{q}")
    with open("records.jsonl", "w") as f:
        for r in recs:
            f.write(json.dumps(r, ensure_ascii=False) + "\n")
    open("leads.tsv", "w").write("\n".join(tsv) + "\n")
    print(len(recs) // 2, "topics;", "missing:", missing)


if __name__ == "__main__":
    main()
