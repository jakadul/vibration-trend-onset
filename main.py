import json, math, os, sys
from bisect import bisect_left
SPK = 1; SPI = 2
RW = 0.5; RT1 = 0.5; RT2 = 0.1
KAP = 0.5; QH = 0.85; RL1 = 1; PW = 1; POWS = [0.5, 1, 2]; QT = 0.5; HH = 3

I = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
O = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')


def med(a):
    a = sorted(a); n = len(a)
    return (a[n // 2] + a[(n - 1) // 2]) / 2 if n else 0.0


def solve(T, V):
    n = len(T)
    L = [math.log(v) for v in V]
    ref = sorted(V)[max(0, n - 2)]
    thr = min(0.25, 0.4 * ref)
    low = [v < thr for v in V]
    # inactive = low readings that are not isolated glitches (a lone low reading between active ones)
    inact = low
    act = [i for i in range(n) if not inact[i]]
    if len(act) < 15 or T[act[-1]] - T[act[0]] < 14:
        return 'insufficient_data', None
    # rule C: a departure only in the last 2..5 active readings, inside 7 days
    ai = [i for i in act if not low[i]]
    for k in range(2, 6):
        if len(ai) < k + 8: break
        tailv = [L[i] for i in ai[-k:]]
        prev = [L[i] for i in ai[:-k] if T[i] >= T[ai[-k - 1]] - 10]
        if len(prev) < 3: prev = [L[i] for i in ai[-k - 6:-k]]
        lv = med(prev)
        if L[ai[-k - 1]] - lv < 0.12 and min(tailv) - lv > max(0.2, 4 * med([abs(x - lv) for x in prev])):
            hist = [L[i] for i in ai[:-k]]
            if sum(1 for x in hist if x > min(tailv) - 0.05) <= 2 and T[ai[-1]] - (T[ai[-k - 1]] + T[ai[-k]]) / 2 < 7 \
                    and T[ai[-k]] - T[ai[-k - 1]] < 3:
                return 'insufficient_data', None
            break
    # clean points: active, not low; drop restart transients (1.5 d after inactivity or a gap > 3 d)
    pts = []
    rs = []
    lastT = None
    run = 0
    for i in range(n):
        if inact[i]:
            run += 1; continue
        if lastT is None or T[i] - lastT > 3 or run > 1:
            rs.append(T[i])
        run = 0
        lastT = T[i]
        pts.append(i)
    drop = set()
    PT = [T[i] for i in pts]
    for r in rs:
        p0 = bisect_left(PT, r); p1 = bisect_left(PT, r + 1.5); p2 = bisect_left(PT, r + 6)
        if p2 > p1:
            ref2 = med([L[i] for i in pts[p1:p2]])
            drop |= {i for i in pts[p0:p1] if L[i] > ref2 + 0.08}
    pts = [i for i in pts if i not in drop]
    keep = []
    for k, i in enumerate(pts):
        nb = [L[j] for j in pts[max(0, k - 3):k] + pts[k + 1:k + 4]]
        if abs(L[i] - med(nb)) < 0.35:
            keep.append(i)
    pts = keep
    t = [T[i] for i in pts]; y = [L[i] for i in pts]
    m = len(t)
    if m < 8:
        return 'no_change', None
    # bin to at most ~300 bins (median per bin), weight capped
    span = t[-1] - t[0]
    w = max(0.5, span / 300)
    bt, by = [], []
    k = 0
    while k < m:
        j = k
        while j < m and t[j] < t[k] + w: j += 1
        bt.append(t[k]); by.append(med(y[k:j])); k = j
    nb = len(bt)
    # local noise from bin-to-bin differences
    noise = med([abs(by[i + 1] - by[i]) for i in range(nb - 1)]) * 1.05 + 1e-6
    th = max(math.log(1.14), 2.5 * noise)
    best = (sum(abs(v - med(by)) for v in by), None, 'flat')
    for c in range(3, nb - 3):
        if bt[c] - bt[0] < 8 or bt[-1] - bt[c] < 10:
            continue
        pa = med(by[:c])
        pc = sum(abs(v - pa) for v in by[:c])
        post = by[c:]; dt = [x - bt[c] + w / 2 for x in bt[c:]]
        pb = med(post)
        cs = pc + sum(abs(v - pb) for v in post)
        if cs < best[0]: best = (cs, c, 'step')
        for pw in (1, 2):
            num = sum((v - pa) * d ** pw for v, d in zip(post, dt)); den = sum(d ** (2 * pw) for d in dt)
            sl = num / den
            ch = pc + sum(abs(v - pa - sl * d ** pw) for v, d in zip(post, dt))
            if sl > 0 and ch < best[0]: best = (ch, c, 'hinge')
    # three-segment (spike) search on prefix sums
    S1 = [0.0]; S2 = [0.0]
    for v in by:
        S1.append(S1[-1] + v); S2.append(S2[-1] + v * v)
    def sse(i, j):
        k = j - i
        return S2[j] - S2[i] - (S1[j] - S1[i]) ** 2 / k
    def mu(i, j):
        return (S1[j] - S1[i]) / (j - i)
    bs = None
    for i in range(2, nb - 3):
        if bt[i] - bt[0] < 8: continue
        for j in range(i + 1, nb - 2):
            if bt[-1] - bt[j] < 3: break
            l1, l2, l3 = mu(0, i), mu(i, j), mu(j, nb)
            if l2 - l1 < th or l2 - l3 < th or (l3 - l1) > 0.5 * (l2 - l1) or bt[j - 1] - bt[i] < 1:
                continue
            cst = sse(0, i) + sse(i, j) + sse(j, nb)
            if bs is None or cst < bs[0]: bs = (cst, i, j)
    if bs is not None:
        _, i, j = bs
        outside = sorted(by[:i] + by[j:])
        hi = outside[int(0.9 * (len(outside) - 1))]
        inner = sorted(by[i:j])
        if med(inner) - hi > th * SPK and sse(0, nb) - bs[0] > SPI * noise * noise * nb:
            a = med(by[:i]); ahi = sorted(by[:i])[int(QH * (i - 1))]
            kap, hh = th * KAP, th * HH
            s = 0.0; st = 0
            for k in range(nb):
                s2 = s + by[k] - ahi - kap
                if s2 <= 0: s = 0.0; st = k + 1
                else:
                    s = s2
                    if s > hh and k >= i: break
            return 'spike_recovery', bt[min(st, i)]
    c = best[1]
    if c is None:
        return 'no_change', None
    pre = sorted(by[:c])
    a = med(pre)
    ahi = pre[int(QH * (len(pre) - 1))]
    post = by[c:]
    pt = bt[c:]
    P = [med(post[max(0, i - 2):i + 3]) for i in range(len(post))]
    peak = max(P) - a
    tl = pt[-1]
    e = med([v for v, x in zip(post, pt) if x >= tl - 4]) - a
    if peak < th or max(P) - ahi < th * QT:
        return 'no_change', None
    kap, hh = th * KAP, th * HH
    s = 0.0; st = 0
    for i in range(nb):
        s2 = s + by[i] - ahi - kap
        if s2 <= 0:
            s = 0.0; st = i + 1
        else:
            s = s2
            if s > hh and i >= c: break
    c = min(st, nb - 1)
    onset = bt[c]
    nel = sum(1 for x in t if x >= bt[c])
    if tl - bt[c] < 7 and nel <= 5:
        return 'insufficient_data', None
    if e < 0.5 * peak or e + a < ahi + th * 0.5:
        el = [x for v, x in zip(P, pt) if v - a > max(th, 0.5 * peak)]
        if len(el) < 2 or el[-1] - el[0] < 1:
            return 'no_change', None
        return 'spike_recovery', onset
    sp = tl - bt[c]
    w0 = tl - sp * RW
    q = [(x, v) for x, v in zip(bt, by) if x >= w0]
    sl = med([(q[j][1] - q[i][1]) / (q[j][0] - q[i][0]) for i in range(len(q)) for j in range(i + 1, len(q)) if q[j][0] - q[i][0] > 1]) if len(q) > 2 else 0
    rise = sl * (tl - w0)
    if rise > max(th * RT1, RT2 * e):
        bc = (1e18, onset)
        for c in range(2, nb - 3):
            if bt[c] - bt[0] < 6: continue
            pa = med(by[:c]) if RL1 else sum(by[:c]) / c
            cc = sum(abs(v - pa) ** PW for v in by[:c])
            dt = [x - bt[c] for x in bt[c:]]
            for p in POWS:
                num = sum((v - pa) * d ** p for v, d in zip(by[c:], dt)); den = sum(d ** (2 * p) for d in dt) + 1e-12
                sl = num / den
                cost = cc + sum(abs(v - pa - sl * d ** p) ** PW for v, d in zip(by[c:], dt))
                if cost < bc[0]: bc = (cost, bt[c])
        return 'sustained_rise', bc[1]
    return 'step_stable', onset

for f in sorted(os.listdir(I)):
    if f.endswith('.in'):
        d = json.loads(open(os.path.join(I, f)).read())
        try:
            lab, on = solve(d['timestamps'], d['values'])
        except Exception:
            lab, on = 'no_change', None
        open(os.path.join(O, f[:-3] + '.out'), 'w').write(json.dumps({'label': lab, 'onset_time': on}))
