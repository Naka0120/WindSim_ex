"""Verify a tar stream (stdin) against manifests made on the VM.

argv[1]: sha256sum manifest of regular files  (find -type f | xargs sha256sum)
argv[2]: symlink manifest "path -> target"     (find -type l -printf "%p -> %l\\n")   [optional]
argv[3]: directory manifest, one path per line  (find -type d)                        [optional]
Hard links in the archive are resolved to their target (a file's hash, or a symlink's target).
Exit 0 only if every file hash, symlink target and directory matches with nothing missing or extra."""
import hashlib, json, sys, tarfile

norm = lambda p: p[2:] if p.startswith("./") else p
files = {}
for ln in open(sys.argv[1]):
    h, p = ln.rstrip("\n").split("  ", 1); files[norm(p)] = h
links = {}
if len(sys.argv) > 2:
    for ln in open(sys.argv[2]):
        p, t = ln.rstrip("\n").split(" -> ", 1); links[norm(p)] = t
dirs = set()
if len(sys.argv) > 3:
    dirs = {norm(ln.rstrip("\n")) for ln in open(sys.argv[3]) if ln.strip()}

seen_f, seen_l, seen_d, kind = {}, {}, set(), {}
with tarfile.open(fileobj=sys.stdin.buffer, mode="r|") as tf:
    for m in tf:
        name = norm(m.name).rstrip("/")
        if m.isfile():
            f = tf.extractfile(m); h = hashlib.sha256()
            for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
            seen_f[name] = h.hexdigest(); kind[name] = "f"
        elif m.issym():
            seen_l[name] = m.linkname; kind[name] = "l"
        elif m.islnk():
            tgt = norm(m.linkname)
            if kind.get(tgt) == "l": seen_l[name] = seen_l[tgt]; kind[name] = "l"
            else: seen_f[name] = seen_f.get(tgt, "MISSING_LINK_TARGET"); kind[name] = "f"
        elif m.isdir():
            seen_d.add(name)
        else:
            kind[name] = "other"

def cmp(expected, seen):
    bad = [p for p in seen if p in expected and expected[p] != seen[p]]
    return bad, [p for p in expected if p not in seen], [p for p in seen if p not in expected]

fb, fm, fe = cmp(files, seen_f)
lb, lm, le = cmp(links, seen_l) if len(sys.argv) > 2 else ([], [], [])
dm = sorted(dirs - seen_d) if dirs else []; de = sorted(seen_d - dirs) if dirs else []
other = [p for p, k in kind.items() if k == "other"]
res = dict(files=dict(manifest=len(files), archive=len(seen_f), mismatched=fb[:20], missing=fm[:20], extra=fe[:20]),
           symlinks=dict(manifest=len(links), archive=len(seen_l), mismatched=lb[:20], missing=lm[:20], extra=le[:20]),
           dirs=dict(manifest=len(dirs), archive=len(seen_d), missing=dm[:20], extra=de[:20]),
           other_entries=other[:20],
           ok=not (fb or fm or fe or lb or lm or le or dm or de or other))
print(json.dumps(res, indent=1)); sys.exit(0 if res["ok"] else 1)
