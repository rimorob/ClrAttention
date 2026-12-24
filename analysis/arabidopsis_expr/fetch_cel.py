"""Download the raw CEL files of the AtGenExpress series (GEO) and keep only the arrays listed in the series matrices.
    python3 -I analysis/arabidopsis_expr/fetch_cel.py
Only members named like GSM<digits>...CEL[.gz] are written, one at a time, under their base name; nothing else is
unpacked. Each series archive is deleted after its arrays are written. Expression only: no truth file is read."""
import glob, gzip, hashlib, os, re, subprocess, sys, tarfile

src = "data/arabidopsis/geo_series_matrix"; tmp = "data/arabidopsis/cel_tar"; dst = "data/arabidopsis/cel"
os.makedirs(tmp, exist_ok=True); os.makedirs(dst, exist_ok=True)
name_ok = re.compile(r"^(GSM\d+)[A-Za-z0-9_.\-]*\.cel(\.gz)?$", re.I)

def have():
    return {m.group(1): f for f in os.listdir(dst) if (m := name_ok.match(f))}

rows = []
for f in sorted(glob.glob(f"{src}/*_series_matrix.txt.gz")):
    g = os.path.basename(f).split("_")[0]
    with gzip.open(f, "rt", errors="replace") as h:
        for line in h:
            if line.startswith("!Sample_geo_accession"):
                gsm = re.findall(r"GSM\d+", line); break
    rows.append((g, gsm))
wanted = sum(len(x) for _, x in rows)
print(f"{len(rows)} series, {wanted} arrays wanted", flush=True)

for g, gsm in rows:
    if all(s in have() for s in gsm):
        continue
    tar = f"{tmp}/{g}_RAW.tar"
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{g[:-3]}nnn/{g}/suppl/{g}_RAW.tar"
    subprocess.run(["curl", "-sS", "--fail", "--retry", "5", "-C", "-", "-o", tar, url], check=True)
    with tarfile.open(tar) as t:
        for m in t.getmembers():
            hit = name_ok.match(m.name)
            if not (m.isfile() and hit and hit.group(1) in gsm):
                continue
            with t.extractfile(m) as r, open(f"{dst}/{m.name}", "wb") as w:
                while block := r.read(1 << 20):
                    w.write(block)
    os.remove(tar)
    print(f"{g}: {sum(s in have() for s in gsm)}/{len(gsm)} arrays", flush=True)

got = have(); missing = [s for _, x in rows for s in x if s not in got]
with open("data/arabidopsis/cel_manifest.tsv", "w") as out:
    for g, gsm in rows:
        for s in gsm:
            if s in got:
                p = f"{dst}/{got[s]}"
                out.write(f"{g}\t{s}\t{got[s]}\t{os.path.getsize(p)}\t{hashlib.sha256(open(p, 'rb').read()).hexdigest()}\n")
print(f"done: {len(got)} arrays on disk, {len(missing)} missing {missing[:10]}", flush=True)
sys.exit(1 if missing else 0)
