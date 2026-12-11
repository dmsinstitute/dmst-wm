Scripts that added general-knowledge batches to WM DMST (Claude, 2026-12-07). Each record pair is a quoted Wikipedia
passage at a fixed revision (observation: link = action=raw URL with oldid, link_sha256 = sha256 of that wikitext) and
Claude's statement of the principle (informal hypothesis, from = that observation).

- topics.py + fetch_batch.py + build.py + overrides.py: 163 principles (math 57, physics 54, coding 52).
  Run in a scratch folder: python fetch_batch.py titles.txt (titles from topics.py), then python build.py -> records.jsonl,
  then: python3 tools/wmfs.py add --author <model id> DMST_WM records.jsonl (trial on a copy first).
