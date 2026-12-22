"""Print the decisive interpretation in the termination proof of the corrected depth-0 system (Section 86):
natural matrices of dimension 4, entries of 2 bits, on the reversed strings, for the six rules left after the
arctic rounds.   usage: depth0_certificate.py LAB WORK TIMEOUT"""
import sys, os, json
LAB, WORK, TMO = sys.argv[1], sys.argv[2], int(sys.argv[3])
sys.path.insert(0, LAB); os.makedirs(WORK, exist_ok=True)
import rewrite_termination as rt
rt.SCRATCH = WORK
rules = [("01>", "0a>"), ("0a", "b1"), ("1a", "a0"), ("<a", "<1"), ("0b", "b0"), ("1b", "a1")]
res = rt.solve_round(rules, [], rt.alphabet_of(rules), "natural", 4, 2, True, TMO, "d0cert")
print("status", res["status"], "| strict rules:", res.get("strict"))
if res["status"] == "SAT":
    json.dump(res["interp"], open(os.path.join(WORK, "d0cert.json"), "w"))
    print(json.dumps(res["interp"])[:3000])
