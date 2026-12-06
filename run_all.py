#!/usr/bin/env python3
"""DockCheck replay - re-run the 7 scripts behind every replay number in the Blaise xTech Phase I pitch
(incl. the shipment/receipt pair check, supplier-history layer and UNSURE band) and compare with the saved results (relative tolerance 1e-9).

    python3 run_all.py            # uses ./data (bundled, CC BY 4.0)
    python3 run_all.py --fetch    # re-download the 8 public inputs into ./data first

Exit 0 = all inputs match their sha256 and all 7/7 results are identical; 1 = a result differs; 2 = an input is missing or differs."""
import hashlib, json, os, shutil, subprocess, sys, tempfile, urllib.request, zipfile, io

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
SCRIPTS = {"glycol_sep_result.json": "glycol_sep.py", "glycol_openset_result.json": "glycol_openset.py",
           "glass_bg_result.json": "glass_bg.py", "ww_bridge_result.json": "ww_bridge.py",
           "openset_785_result.json": "openset_785.py", "pair_check_result.json": "pair_check.py",
           "ambiguous_band_result.json": "ambiguous_band.py"}
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7618519"
ZEN = "https://zenodo.org/records/3614035/files/FT-Raman_spc_file_format.zip?download=1"
ZEN785 = "https://zenodo.org/records/3614035/files/LF-785.zip?download=1"
ZP = "zenodo3614035/ftspc/FT-Raman_spc/"
# relative path -> (sha256, where it comes from)
INPUTS = {
    "pmc7618519/supp/EMS211587-f002.jpg": ("00e6764813f57645039e1787a82b6f50f39c475c6861e3540a682232994f045e", EPMC + "/supplementaryFiles"),
    "pmc7618519/supp/EMS211587-f003.jpg": ("19a5075097249cc3d18f4806b9fec5acf08e27f1cc90b355eae815a1bf805623", EPMC + "/supplementaryFiles"),
    "pmc7618519/fulltext.xml": ("ac3432144e2c4a99be53a50da626b0f51d6993854c6583db1d4ee7e8fb18bf1b", EPMC + "/fullTextXML"),
    ZP + "4_Monomeric polyols/25_alpha_propylene_glycol_PSM_FT-Raman.spc": ("a50b25c37a2624fbe2c89d18a4c789ab4dcf17111402d21a9d8822f4ff89397c", ZEN),
    ZP + "4_Monomeric polyols/26_beta_propylene_glycol_Scharlau_FT-Raman.spc": ("54cbcb0545c5bb889424b7684390c09b62465d4de396acf61d1fe6847fea65fd", ZEN),
    ZP + "4_Monomeric polyols/29_D-sorbitol_Sigma_FT-Raman.spc": ("7733a32923777e68b8b6248619268ba98965f345180b4bbe224a66652ea56a1b", ZEN),
    ZP + "9_Polymers/64_polyethylene_glycol_400_BDH_FT-Raman.spc": ("8463ec1edb422f8c60769119a7b38c4e1ad5ed2b4c8aa91d108df73996a6c530", ZEN),
    "zenodo3614035/LF-785.zip": ("0ea500d7f51b2446f57523883c40f2f3e4551321a30c168e89dca10cf14713ce", ZEN785),
}
TOL = 1e-9


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def diff(a, b, path=""):
    out = []
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            out += [f"{path}/{k}: only one side"] if (k not in a or k not in b) else diff(a[k], b[k], f"{path}/{k}")
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            out.append(f"{path}: length {len(a)} != {len(b)}")
        else:
            for i, (x, y) in enumerate(zip(a, b)):
                out += diff(x, y, f"{path}[{i}]")
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool):
        if abs(a - b) > TOL * max(1.0, abs(a), abs(b)):
            out.append(f"{path}: {a} != {b}")
    elif a != b:
        out.append(f"{path}: {a!r} != {b!r}")
    return out[:5]


def fetch():
    def get(u):
        return urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "dockcheck-replay"}), timeout=120).read()
    z = zipfile.ZipFile(io.BytesIO(get(EPMC + "/supplementaryFiles")))
    for n in ("EMS211587-f002.jpg", "EMS211587-f003.jpg"):
        os.makedirs(os.path.join(DATA, "pmc7618519/supp"), exist_ok=True)
        open(os.path.join(DATA, "pmc7618519/supp", n), "wb").write(z.read(n))
    open(os.path.join(DATA, "pmc7618519/fulltext.xml"), "wb").write(get(EPMC + "/fullTextXML"))
    z = zipfile.ZipFile(io.BytesIO(get(ZEN)))
    for rel in INPUTS:
        if rel.startswith(ZP):
            dst = os.path.join(DATA, rel)
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            open(dst, "wb").write(z.read(rel[len("zenodo3614035/ftspc/"):]))
    open(os.path.join(DATA, "zenodo3614035/LF-785.zip"), "wb").write(get(ZEN785))  # whole zip, unmodified


def check_inputs():
    bad = []
    for rel, (h, src) in INPUTS.items():
        p = os.path.join(DATA, rel)
        if not os.path.exists(p):
            bad.append(f"missing {rel} (source {src})")
        elif sha(p) != h:
            bad.append(f"sha256 differs {rel} (source {src})")
    return bad


def main(argv):
    if "--fetch" in argv:
        fetch()
    bad = check_inputs()
    if bad:
        print("inputs FAIL:\n  " + "\n  ".join(bad))
        return 2
    print(f"inputs {len(INPUTS)}/{len(INPUTS)} sha256 match")
    tmp = tempfile.mkdtemp(prefix="dockcheck-replay-")
    env = dict(os.environ, BLAISE_DATA=DATA)
    same = 0
    try:
        for s in SCRIPTS.values():
            shutil.copy2(os.path.join(HERE, s), tmp)
        for name, s in SCRIPTS.items():
            p = subprocess.run([sys.executable, os.path.join(tmp, s)], cwd=tmp, env=env, capture_output=True, text=True, timeout=900)
            fp = os.path.join(tmp, name)
            if p.returncode != 0 or not os.path.exists(fp):
                print(f"  {name}: RUN FAILED rc={p.returncode} {p.stderr[-300:]}")
                continue
            d = diff(json.load(open(os.path.join(HERE, "expected", name), encoding="utf-8")), json.load(open(fp, encoding="utf-8")))
            print(f"  {name}: {'same' if not d else 'DIFFERS ' + '; '.join(d)}")
            same += not d
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print(f"results {same}/{len(SCRIPTS)} same")
    return 0 if same == len(SCRIPTS) else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
