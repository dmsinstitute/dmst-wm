"""Fetch many Wikipedia articles' current wikitext in batched API calls (50 titles per request), saving each as
NAME.wiki with its revision id. The link recorded is the action=raw URL at that revision; its sha256 is of the same
wikitext bytes (checked against action=raw for a sample)."""
import hashlib, json, re, sys, time, urllib.parse, urllib.request, urllib.error
UA = {"User-Agent": "wm-research-script/0.1 (generic client)"}
def get(url):
    for i in range(6):
        try:
            time.sleep(2)
            return urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=120).read()
        except urllib.error.HTTPError as e:
            if e.code != 429: raise
            time.sleep(30 * (i + 1))
    raise SystemExit("rate limited")
titles = [l.strip() for l in open(sys.argv[1]) if l.strip()]
done = set()
try:
    for l in open("index.jsonl"): done |= set(json.loads(l))
except FileNotFoundError: pass
todo = [t for t in titles if t not in done]
for k in range(0, len(todo), 50):
    chunk = todo[k:k + 50]
    q = json.loads(get("https://en.wikipedia.org/w/api.php?action=query&format=json&formatversion=2&redirects=1&prop=revisions&rvprop=ids|content&rvslots=main&titles=" + urllib.parse.quote("|".join(chunk))))["query"]
    back = {}
    for m in q.get("normalized", []) + q.get("redirects", []):
        back[m["to"]] = back.get(m["from"], m["from"])
    for p in q["pages"]:
        if "missing" in p or "revisions" in p is False:
            print("MISSING", p.get("title")); continue
        r = p["revisions"][0]; content = r["slots"]["main"]["content"].encode()
        real = p["title"]; asked = real
        while asked in back: asked = back[asked]
        name = re.sub(r"\W+", "_", real)
        open(name + ".wiki", "wb").write(content)
        url = f"https://en.wikipedia.org/w/index.php?title={urllib.parse.quote(real.replace(' ', '_'))}&oldid={r['revid']}&action=raw"
        e = {"title": real, "url": url, "sha256": hashlib.sha256(content).hexdigest(), "file": name + ".txt"}
        key = asked if asked in chunk else next((t for t in chunk if t.replace("_", " ").lower() == real.lower()), asked)
        open("index.jsonl", "a").write(json.dumps({key: e}) + "\n")
        print(key, "->", real, r["revid"], len(content), flush=True)
