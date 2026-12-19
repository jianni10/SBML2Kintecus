"""mechv_parse.py -- parse Kintecus -MECHV output (VIEW.TXT) for each mechv/<ID>/ into a dict per model."""
import re, os

ANSI = re.compile(r"\x1b\[[0-9;?]*[a-zA-Z]")


def section(v, start, end):
    a = v.find(start)
    if a < 0:
        return ""
    b = v.find(end, a + len(start)) if end else -1
    return v[a:b if b > 0 else len(v)]


def loop_lines(block):
    """line numbers of the reactions of each listed loop (first column '[ line ]' entries)."""
    loops = []
    for part in block.split("This illegal loop is composed")[1:] + block.split("Reactions composing this illegal loop")[1:]:
        tab = part.split("And the actual reactions")[0]
        loops.append([int(x) for x in re.findall(r"^\s*[+-]?\s*\d+\s*,?\s*\[\s*(\d+)\s*\]", tab, re.M)])
    return loops


def parse(d):
    p = os.path.join(d, "view.txt")
    if not os.path.exists(p):
        return dict(ran=False, error="no VIEW.TXT")
    v = ANSI.sub("", open(p, encoding="latin-1", errors="replace").read())
    r = dict(ran="Performing mechanism validation" in v)
    fat = re.search(r"FATAL Error #\s*(\d+)", v)
    r["fatal"] = int(fat.group(1)) if fat else None
    r["fatal_constant"] = "Cannot do network analysis" in v
    r["null_warning"] = "THE SPECIES: 'NULL'" in v
    r["no_reversible"] = "There are no Reversible Reactions" in v
    r["no_irreversible"] = "There are NO additional irreversible reactions" in v
    r["c1_skipped"] = "Microscopic reversibility test SKIPPED" in v
    c1 = section(v, "Performing Microscopic Reversibility", "Adding in an additional") or \
        section(v, "Performing Microscopic Reversibility", "There are NO additional")
    r["c1_failures"] = c1.count("Consistency Test FAILURE")
    r["c1_loops"] = [sorted(set(x)) for x in re.findall(r"in your MODEL spreadsheet\s*\n((?:\s*\d+\s*,\s*\d+\s*\[\s*\d+\s*\]\s*\n)+)", c1)
                     and [list(map(int, re.findall(r",\s*(\d+)\s*\[", blk))) for blk in
                          re.findall(r"in your MODEL spreadsheet\s*\n((?:\s*\d+\s*,\s*\d+\s*\[\s*\d+\s*\]\s*\n)+)", c1)]]
    p1 = section(v, "Performing Reversible Reactions Loop Analysis on FULL MECHANISM", "PART2: Now check")
    p2 = section(v, "PART2: Now check", "Now Performing Linear Programming")
    lp = section(v, "Now Performing Linear Programming", "The following mechanism loop issues")
    r["c2"] = "FOR FULL MECHANISM there are reactions that have INVALID LOOPS" in p1 or "In first rho-reduction" in v
    r["c3"] = "Part II: FOR FULL MECHANISM there are reactions that have INVALID LOOPS" in p2 or "In second rho-reduction" in v
    r["c4"] = "LP HAS LOCATED" in lp or "In the Linear-Programming: One or more" in v
    r["c2_loops"] = p1.count("This illegal loop is composed")
    r["c3_loops"] = p2.count("This illegal loop is composed")
    r["c4_loops"] = lp.count("LP HAS LOCATED")
    r["c2_lines"] = sorted({x for l in loop_lines(p1) for x in l})
    r["c3_lines"] = sorted({x for l in loop_lines(p2) for x in l})
    r["c4_lines"] = sorted({x for l in loop_lines(lp) for x in l})
    r["lp_incomplete"] = "it may be incomplete" in lp
    r["lp_dense_warning"] = "D_DENSE_LP" in v
    r["lp_ran"] = bool(lp)
    r["summary_c1"] = "One or more microscopic reversibility inconsistencies were found" in v
    r["ended"] = "Ending mechanism validation" in v or "There are NO additional irreversible reactions" in v
    r["reaction_text_zero"] = bool(re.search(r"^\s*(?:\+ )?\[0\]\s*$", v, re.M))
    return r


if __name__ == "__main__":
    import sys, json
    for d in sys.argv[1:]:
        print(d, json.dumps(parse(d)))
