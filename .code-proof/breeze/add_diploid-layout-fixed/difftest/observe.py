"""Native observables of one sample, from driver lines `[n ap gp cert] => FORMAT\tSAMPLE`.

col: the `:` in the sample; vals: entries printed (GT counts as one, a `.`
placeholder as one); ok: every subfield present holds its FORMAT key's
Number= count of values (DS, AP1, AP2: n - 1; GP: n(n + 1)/2), or the one
entry `.` when that count is 0, and there are no more subfields than keys.
Trailing subfields may be absent, as VCF allows.
A line without a FORMAT\tSAMPLE result is left out: failed to run.
"""

import sys

for line in sys.stdin:
    key, sep, res = line.rstrip("\n").partition("] => ")
    if not sep or "\t" not in res:
        continue
    n = int(key[1:].split()[0])
    fmt, sample = res.split("\t", 1)
    keys, subs = fmt.split(":"), sample.split(":")
    number = {"DS": n - 1, "AP1": n - 1, "AP2": n - 1, "GP": n * (n + 1) // 2}
    vals = 1 + sum(len(s.split(",")) for s in subs[1:])

    def holds(k):
        want = number[keys[k]]
        return subs[k] == "." if want == 0 else "." not in subs[k].split(",") and len(subs[k].split(",")) == want

    ok = len(subs) <= len(keys) and all(holds(k) for k in range(1, len(subs)))
    print(f"{key}] => col={sample.count(':')} vals={vals} ok={int(ok)}")
