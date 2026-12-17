"""Native observables of one phased record, from driver lines
`[ns mask] => GT\tS0\t...\thap=H\tnhaps=N\tnsamp=K`.

tabs: sample fields printed; nsamp: n_samples; hapeq: hap_cnt == n_haps;
ok: every sample field is `a1|a2` exactly when bit s of mask is set (diploid)
and a bare `a1` otherwise, with no `:`, tabs == ns, nsamp == ns, hapeq.
A line without a result is left out: failed to run.
"""

import sys

for line in sys.stdin:
    key, sep, res = line.rstrip("\n").partition("] => ")
    if not sep or "\thap=" not in res:
        continue
    ns, mask = (int(x) for x in key[1:].split())
    fields = res.split("\t")
    tail = dict(f.split("=") for f in fields[-3:])
    fmt, samples = fields[0], fields[1:-3]
    hapeq = int(tail["hap"] == tail["nhaps"])
    nsamp = int(tail["nsamp"])
    good = fmt == "GT" and all(
        ":" not in g and g.count("|") == (mask >> s) & 1 and len(g.split("|")) == 1 + ((mask >> s) & 1)
        for s, g in enumerate(samples)
    )
    ok = good and len(samples) == ns and nsamp == ns and hapeq
    print(f"{key}] => tabs={len(samples)} nsamp={nsamp} hapeq={hapeq} ok={int(ok)}")
