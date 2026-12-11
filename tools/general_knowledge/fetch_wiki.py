"""Fetch Wikipedia articles at a fixed revision (raw wikitext), store bytes, sha256 and a markup-stripped text."""
import hashlib, json, re, sys, urllib.error, urllib.parse, urllib.request
UA = {"User-Agent": "wm-research-script/0.1 (generic client)"}
import time
def get(url):
    for i in range(6):
        try:
            time.sleep(3)
            return urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=60).read()
        except urllib.error.HTTPError as e:
            if e.code != 429: raise
            time.sleep(30 * (i + 1))
    raise SystemExit("rate limited")
def strip(t):
    t = re.sub(r"<ref[^>/]*/>", "", t); t = re.sub(r"<ref.*?</ref>", "", t, flags=re.S)
    for _ in range(4): t = re.sub(r"\{\{[^{}]*\}\}", "", t)
    t = re.sub(r"\[\[(?:File|Image):.*?\]\]\n", "", t)
    t = re.sub(r"\[\[([^|\]]*\|)?([^\]]*)\]\]", r"\2", t); t = re.sub(r"'{2,}", "", t)
    t = re.sub(r"<[^>]+>", "", t); return t
out = {}
for title in sys.argv[1:]:
    q = get("https://en.wikipedia.org/w/api.php?action=query&format=json&prop=revisions&rvprop=ids&redirects=1&titles=" + urllib.parse.quote(title))
    page = next(iter(json.loads(q)["query"]["pages"].values()))
    rev = page["revisions"][0]["revid"]; real = page["title"]
    url = f"https://en.wikipedia.org/w/index.php?title={urllib.parse.quote(real.replace(' ', '_'))}&oldid={rev}&action=raw"
    raw = get(url)
    name = re.sub(r"\W+", "_", real)
    open(name + ".wiki", "wb").write(raw); open(name + ".txt", "w").write(strip(raw.decode()))
    out[title] = {"title": real, "url": url, "sha256": hashlib.sha256(raw).hexdigest(), "file": name + ".txt"}
    print(title, "->", real, rev, len(raw), flush=True)
    open("index.jsonl", "a").write(json.dumps({title: out[title]}) + "\n")
