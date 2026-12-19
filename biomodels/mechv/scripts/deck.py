import sys, json, os
sys.path.insert(0,'/home/claude/sbml2kintecus/biomodels/runkintpack')
import runkintpack as RK
def reactions(pack):
    rows = pack["grids"]["model"]["rows"]
    return [r for r in rows if r and str(r[0]).strip() and not str(r[0]).lstrip().startswith("#") and str(r[0]).strip().upper() != "END"]
def write(packfile, d, release=True):
    pack = json.load(open(packfile)); os.makedirs(d, exist_ok=True)
    hdr = pack["grids"]["species"].get("header") or pack["grids"]["species"].get("columns")
    released = []
    if release:
        for r in pack["grids"]["species"]["rows"]:
            name = str(r[0]).strip() if r else ""
            if name and not name.startswith("#") and name.upper() != "END":
                if len(r) > 6 and str(r[6]).strip().upper() not in ("NO", "N", ""):
                    released.append(f"{name}={r[6]}"); r[6] = "No"
    RK.Deck(pack).write(d, False)
    return pack, released
if __name__ == "__main__":
    p, rel = write(sys.argv[1], sys.argv[2]); print(len(reactions(p)), 'lines; released', rel[:6], len(rel))
