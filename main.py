import os
import sys

# Exact set-cover solver for batches of instances (U <= 40, M <= 64,
# T <= 64): minimum number of subsets covering the universe, or -1.
#
# Method: bitmask DFS decision search ("can r subsets cover u?")
# tried for r = lower bound, lower bound + 1, ..., with
#  - duplicate/empty/dominated subset removal,
#  - essential-set forcing and element-dominance dropping on
#    structured instances (several degree-1 elements),
#  - connected-component splitting,
#  - elements renumbered rarest-first, so the branch element is the
#    lowest set bit of the residual mask and the greedy packing loop
#    visits elements rarest-first,
#  - subsets kept size-descending; branch options store complements,
#    so a child residual is one AND,
#  - bounds: greedy cover above; packing and size bounds plus a SWAR
#    gain bound below (the r largest residual gains |(m & u)| must
#    reach |u|), checked before branching at every node with r >= 2,
#    packed gains maintained incrementally with a newly-covered ->
#    packed-sum cache,
#  - r = 1/2/3/4 specializations (can3/can2/cover1 inlined into the
#    r = 4 subtree), parent-side size pruning, sibling dominance
#    (r >= 5), dynamic branch-element choice (r >= 6, SWAR count of
#    size-viable options among the 8 rarest residual elements), and
#    greedy-cover-guided option ordering (the greedy cover's subsets
#    are tried first at the rarest elements' branches when the
#    bound gap is >= 2; the feasible r = optimum search is about
#    half the total time and this steers it), and a cheap
#    redundancy elimination on the greedy cover.  No fail memo:
#    A/B showed dict inserts/lookups for failed residuals cost
#    ~8% more than rechecking those subtrees (hits are rare;
#    sibling dominance covers the common repeats).
# Preprocessing is kept lean (it was ~25-30% of runtime): parse by
# table lookup, union check before dedup so impossible instances
# skip it, SWAR degree counting after dedup, renumber + branch
# tables built in one pass.  Packed gains are biased by +highs and
# complements stored as positive masks, so the gain check and the
# child residual are each a couple of big-int ops.
ESS = True
EDOM = True
REDMODE = 'deg1_2'
COMP = True
# Rarity-weighted subset ordering was A/B-tested on this bounty's
# practice/large/edges files and on synthetic random instances:
# plain size-descending order (from dedup_dom) was faster on both,
# so scoring stays off.
SCORE = False
CFG = dict(gain=1, gain_rmin=2, gain_first=1, pack_rmax=0)
assert CFG['gain'] and CFG['gain_rmin'] <= 2


def dedup_dom(masks, U=0, first=False):
    """Drop duplicates, empties and dominated subsets.  Masks sorted
    by size descending; equal-size masks cannot dominate each other,
    so each size group is checked only against larger kept masks."""
    masks = [m for m in set(masks) if m]
    masks.sort(key=int.bit_count, reverse=True)
    # Adaptive: when all sizes are within 1, dominated subsets are
    # rare and keeping them costs less search than the O(M^2)
    # dominance scan saves (A/B: synth6 -7ms, kinds mostly -1ms).
    # Small M keeps full dedup (cheap, removal rate high).
    if len(masks) > 24:
        rng = masks[0].bit_count() - masks[-1].bit_count()
        if rng <= 1 or (first and rng == 2 and U >= 24):
            return masks
    kept = []
    i = 0
    n = len(masks)
    while i < n:
        sz = masks[i].bit_count()
        grp = []
        ap = grp.append
        while i < n and masks[i].bit_count() == sz:
            m = masks[i]
            i += 1
            for k in kept:
                if m | k == k:
                    break
            else:
                ap(m)
        kept.extend(grp)
    return kept


def compact(masks, alive_bits):
    """Renumber alive elements to 0..U'-1 preserving order."""
    mp = [0] * alive_bits.bit_length()
    b = alive_bits
    i = 0
    while b:
        bit = b & -b
        mp[bit.bit_length() - 1] = 1 << i
        i += 1
        b ^= bit
    out = []
    for m in masks:
        nm = 0
        mm = m & alive_bits
        while mm:
            bit = mm & -mm
            nm |= mp[bit.bit_length() - 1]
            mm ^= bit
        if nm:
            out.append(nm)
    return i, out


def _build_spread():
    # _SPREAD[v]: bits of the 10-bit chunk v spread to byte-sized
    # fields, field for element i at bit offset 8*i.  Summing the
    # spreads of all masks (one accumulator per 10-element chunk)
    # counts degrees in parallel (deg <= 64 fits a byte);
    # acc.to_bytes(U) is the degree list.  10-bit chunks need only
    # 4 lookups per mask for U <= 40 (vs 5 byte chunks) and the
    # single 1024-entry table builds as fast as the old 5 copies.
    tab = [0] * 1024
    for v in range(1, 1024):
        b = v & -v
        tab[v] = tab[v ^ b] | (1 << (8 * (b.bit_length() - 1)))
    return tab


_SPREAD = _build_spread()


def degrees(U, masks):
    t = _SPREAD
    if U > 30:
        a0 = a1 = a2 = a3 = 0
        for m in masks:
            a0 += t[m & 1023]
            a1 += t[(m >> 10) & 1023]
            a2 += t[(m >> 20) & 1023]
            a3 += t[m >> 30]
        acc = a0 | (a1 << 80) | (a2 << 160) | (a3 << 240)
    elif U > 20:
        a0 = a1 = a2 = 0
        for m in masks:
            a0 += t[m & 1023]
            a1 += t[(m >> 10) & 1023]
            a2 += t[m >> 20]
        acc = a0 | (a1 << 80) | (a2 << 160)
    elif U > 10:
        a0 = a1 = 0
        for m in masks:
            a0 += t[m & 1023]
            a1 += t[m >> 10]
        acc = a0 | (a1 << 80)
    else:
        acc = 0
        for m in masks:
            acc += t[m]
    return acc.to_bytes(U, 'little')


def solve_instance(U, masks, union=None):
    # Union may come from the parser.  Union first: unsat
    # instances (~10-15%) skip dedup entirely.  Degrees are
    # computed after dedup: pre-dedup degrees as renumber order
    # were A/B-tested and made search ~15% slower.
    if union is None:
        union = 0
        for m in masks:
            union |= m
    if union != (1 << U) - 1:
        return -1
    masks = dedup_dom(masks, U, True)
    if masks and masks[0] == union:
        return 1
    forced = 0
    deg = degrees(U, masks)
    if REDMODE == 'all':
        do_red = True
    elif REDMODE == 'off':
        do_red = False
    else:
        deg1 = deg.count(1)
        do_red = (deg1 >= 2 if REDMODE == 'deg1_2' else
                  deg1 >= 3 if REDMODE == 'deg1' else
                  deg1 >= 4 if REDMODE == 'deg1_4' else
                  sum(1 for d in deg if d <= 2) >= 6 if REDMODE == 'deg2'
                  else False)
    # reductions to fixpoint: essential forcing + element dominance
    red_changed = False
    if do_red and (ESS or EDOM):
        for _ in range(8):
            if U == 0:
                return forced
            opts_mask = [0] * U
            for j, m in enumerate(masks):
                bit = 1 << j
                mm = m
                while mm:
                    b = mm & -mm
                    opts_mask[b.bit_length() - 1] |= bit
                    mm ^= b
            changed = False
            if ESS:
                ess_sets = set()
                for o in opts_mask:
                    if o and o & (o - 1) == 0:
                        ess_sets.add(o.bit_length() - 1)
                if ess_sets:
                    covered = 0
                    for j in ess_sets:
                        covered |= masks[j]
                    forced += len(ess_sets)
                    masks = [m & ~covered for j, m in enumerate(masks)
                             if j not in ess_sets]
                    U, masks = compact(masks, ((1 << U) - 1) & ~covered)
                    masks = dedup_dom(masks, U)
                    changed = True
                    red_changed = True
            if not changed and EDOM and U > 1:
                deg = [o.bit_count() for o in opts_mask]
                order = sorted(range(U), key=deg.__getitem__)
                alive = [True] * U
                drop = 0
                seen = {}
                for e in order:
                    o = opts_mask[e]
                    if o in seen:
                        alive[e] = False
                        drop |= 1 << e
                    else:
                        seen[o] = e
                for ei in range(U - 1, -1, -1):
                    e = order[ei]
                    if not alive[e]:
                        continue
                    oe = opts_mask[e]
                    de = deg[e]
                    for fi in range(ei):
                        f = order[fi]
                        if deg[f] >= de:
                            break
                        if alive[f] and opts_mask[f] | oe == oe:
                            alive[e] = False
                            drop |= 1 << e
                            break
                if drop:
                    U, masks = compact(masks, ((1 << U) - 1) & ~drop)
                    masks = dedup_dom(masks, U)
                    changed = True
                    red_changed = True
            if not changed:
                break
    if U == 0:
        return forced
    full = (1 << U) - 1
    if red_changed:
        deg = degrees(U, masks)
    # Renumber rarest-first.  deg may be bytes (SWAR degrees) or a
    # list (left by EDOM); deg.__getitem__ works for both.
    # (v_bound's average-option-size tie-break for U >= 24 was
    # merged, ablated, and dropped: in combination it helped
    # practice ~5.5% but hurt edges ~7.8%, large ~2.3% and synth
    # ~0.7%, net negative over two interleaved runs.)
    order = sorted(range(U), key=deg.__getitem__)
    newpos = [0] * U
    for i, e in enumerate(order):
        newpos[e] = i
    # Renumber rarest-first and build elem_opts/conflict/ind in one
    # pass over mask elements.  Masks stay size-descending (dedup
    # order), so sp1 is masks[0]'s size.  elem_opts[e]: complements
    # (positive masks full & ~m) of subsets covering e, best first,
    # kept as a list for the cover-guided sort below; SWAR ind[e]
    # (1 in field i iff mask i covers e), field width from max
    # mask size (gain <= |m|).
    elem_opts = [[] for _ in range(U)]
    conflict = [0] * U
    sp1 = masks[0].bit_count()
    width = sp1.bit_length() + 1
    ind = [0] * U
    nmasks = []
    for i, m in enumerate(masks):
        nm = 0
        elems = []
        mm = m
        while mm:
            b = mm & -mm
            e = newpos[b.bit_length() - 1]
            nm |= 1 << e
            elems.append(e)
            mm ^= b
        nmasks.append(nm)
        cm = full ^ nm
        bit = 1 << (width * i)
        for e in elems:
            elem_opts[e].append(cm)
            conflict[e] |= nm
            ind[e] |= bit
    masks = nmasks
    if COMP and U > 1:
        # Component closure by mask passes (cheaper than BFS over
        # conflict): comp = union of masks meeting comp, to fixpoint.
        comp = conflict[0]
        while comp != full:
            prev = comp
            for m in masks:
                if m & comp:
                    comp |= m
                    if comp == full:
                        break
            if comp == prev:
                break
        if comp != full:
            rest = full ^ comp
            U1, s1 = compact([m for m in masks if m & comp], comp)
            U2, s2 = compact([m for m in masks if m & rest], rest)
            a = solve_instance(U1, s1, (1 << U1) - 1)
            if a < 0:
                return -1
            b_ = solve_instance(U2, s2, (1 << U2) - 1)
            if b_ < 0:
                return -1
            return forced + a + b_
    # sp prefix only: sp[r] = sum of r largest sizes capped at U,
    # built until it reaches U (later entries are never binding:
    # vs <= U <= true sp[r], so the cap changes no prune decision,
    # and us - sp[r-1] <= 0 exactly when the true value is).
    # Size lower bound is then len(sp) - 1.  sp is extended with U
    # to length ub+1 below so sp[r-1] is always indexable in can.
    sp = [0]
    acc = 0
    for m in masks:
        acc += m.bit_count()
        sp.append(acc if acc < U else U)
        if acc >= U:
            break
    # Greedy cover; first pick is masks[0] (largest), later scans
    # stop once the gain cap min(sp1, |u|) is reached.  Same picks
    # as the plain greedy scan.  cover_cms collects the picks'
    # complements (positive masks) for the cover-guided option
    # ordering; only built when that ordering can apply.
    cover_cms = set() if U >= 12 else None
    ub = 1
    picks = [masks[0]]
    u = full ^ masks[0]
    if cover_cms is not None:
        cover_cms.add(u)
    while u:
        best = 0
        bg = 0
        cap = u.bit_count()
        if cap > sp1:
            cap = sp1
        for m in masks:
            g = (m & u).bit_count()
            if g > bg:
                bg = g
                best = m
                if bg == cap:
                    break
        u &= ~best
        picks.append(best)
        ub += 1
        if cover_cms is not None:
            cover_cms.add(full ^ best)
    lb = len(sp) - 1
    x = full
    pack = 0
    while x:
        pack += 1
        x &= ~conflict[(x & -x).bit_length() - 1]
    if pack > lb:
        lb = pack
    # (v_bound's conflict-size-order packing lower bound for
    # U >= 34, gap >= 3 was merged, ablated, and dropped: it raised
    # lb on ~22 of ~490 instances here, but the sort cost exceeded
    # the saved r level -- the gain bound already prunes that level
    # cheaply -- for a consistent ~0.35% net loss in the final
    # configuration.)
    if lb >= ub:
        return forced + ub
    # Cheap greedy-cover redundancy elimination (once/twice bit
    # trick): drop one redundant pick, ub -= 1, keep original
    # cover_cms guidance.
    once = 0
    twice = 0
    for p in picks:
        twice |= once & p
        once |= p
    for i, p in enumerate(picks):
        if not p & ~twice:
            del picks[i]
            ub -= 1
            break
    if lb >= ub:
        return forced + ub
    sp2 = sp[2] if len(sp) > 2 else U
    sp3 = sp[3] if len(sp) > 3 else U
    if len(sp) <= ub:
        sp.extend([U] * (ub + 1 - len(sp)))
    nconf = [full ^ c for c in conflict]
    gain_on = ub >= 3
    highs = t_ones = None
    packed0 = 0
    cp_cache = {}
    if gain_on:
        key = (width, len(masks), sp1)
        cached = _GAIN_CACHE.get(key)
        if cached is None:
            ones = ((1 << (width * len(masks))) - 1) // ((1 << width) - 1)
            cached = (ones << (width - 1),
                      [t * ones for t in range(sp1 + 2)])
            _GAIN_CACHE[key] = cached
        highs, t_ones = cached
        packed0 = sum(ind, highs)

    def gain_desc(ph, t0, tail, r, us, highs=highs, t_ones=t_ones, bc=int.bit_count):
        # Callers have checked (t0-1)*r + tail >= us, so on the
        # first step cnt>=r decides True outright.
        acc = tail
        t = t0 - 1
        cnt = bc((ph - t_ones[t]) & highs)
        if cnt >= r:
            return True
        while True:
            acc += cnt
            t -= 1
            if not t:
                return acc >= us
            if t * r + acc < us:
                return False
            if t * cnt + acc >= us:
                return True
            cnt = bc((ph - t_ones[t]) & highs)
            if cnt >= r:
                return t * r + acc >= us

    def ind_sum(newly, cp_cache=cp_cache, ind=ind, bl=int.bit_length):
        s = 0
        x = newly
        while x:
            b = x & -x
            s += ind[bl(b) - 1]
            x ^= b
        cp_cache[newly] = s
        return s

    def cover1(v, nconf=nconf, elem_opts=elem_opts, bl=int.bit_length):
        e = bl(v & -v) - 1
        if v & nconf[e]:
            return False
        for cm in elem_opts[e]:
            if not v & cm:
                return True
        return False

    def can2(u, us, packed, elem_opts=elem_opts, nconf=nconf,
             sp1=sp1, highs=highs, t_ones=t_ones, gain_desc=gain_desc, bl=int.bit_length, bc=int.bit_count):
        if us <= 2:
            return True
        # Gain check shortcuts (all gain sites): cnt==0 prunes
        # at once (top-r sum <= r*(t0-1) < us; ~48% of checks),
        # cnt*t0>=us passes at once (top-r sum >= cnt*t0+tail).
        t02 = (us + 1) >> 1
        cnt02 = bc((packed - t_ones[t02]) & highs)
        if cnt02 < 2 and cnt02 * t02 < us:
            if not cnt02:
                return False
            tail2 = cnt02
            t2 = t02
            while t2 < sp1:
                t2 += 1
                cnt2 = bc((packed - t_ones[t2]) & highs)
                if not cnt2:
                    break
                tail2 += cnt2
                if (t02 - 1) * 2 + tail2 + (sp1 - t2) * cnt2 < us:
                    return False
                if (t02 - 1) * cnt02 + tail2 >= us:
                    tail2 = -1
                    break
            if tail2 >= 0:
                if (t02 - 1) * 2 + tail2 < us:
                    return False
                if (t02 - 1) * cnt02 + tail2 < us and \
                        not gain_desc(packed, t02, tail2, 2, us):
                    return False
        for cm2 in elem_opts[bl(u & -u) - 1]:
            w2 = u & cm2
            if not w2:
                return True
            if bc(w2) <= sp1:
                e2 = bl(w2 & -w2) - 1
                if not w2 & nconf[e2]:
                    for cm22 in elem_opts[e2]:
                        if not w2 & cm22:
                            return True
        return False

    def can3(u, us, packed, elem_opts=elem_opts, nconf=nconf,
             sp1=sp1, sp2=sp2, highs=highs, t_ones=t_ones,
             gain_desc=gain_desc, cache_get=cp_cache.get, ind_sum=ind_sum, bl=int.bit_length, bc=int.bit_count):
        if us <= 3:
            return True
        t03 = (us + 2) // 3
        cnt03 = bc((packed - t_ones[t03]) & highs)
        if cnt03 < 3 and cnt03 * t03 < us:
            if not cnt03:
                return False
            tail3 = cnt03
            t3 = t03
            while t3 < sp1:
                t3 += 1
                cnt3 = bc((packed - t_ones[t3]) & highs)
                if not cnt3:
                    break
                tail3 += cnt3
                if (t03 - 1) * 3 + tail3 + (sp1 - t3) * cnt3 < us:
                    return False
                if (t03 - 1) * cnt03 + tail3 >= us:
                    tail3 = -1
                    break
            if tail3 >= 0:
                if (t03 - 1) * 3 + tail3 < us:
                    return False
                if (t03 - 1) * cnt03 + tail3 < us and \
                        not gain_desc(packed, t03, tail3, 3, us):
                    return False
        for cm3 in elem_opts[bl(u & -u) - 1]:
            v3 = u & cm3
            vs3 = bc(v3)
            if vs3 > sp2:
                continue
            if vs3 <= 2:
                return True
            newly3 = u ^ v3
            s3 = cache_get(newly3)
            p3 = packed - (s3 if s3 is not None else ind_sum(newly3))
            t03b = (vs3 + 1) >> 1
            cnt03b = bc((p3 - t_ones[t03b]) & highs)
            if cnt03b < 2 and cnt03b * t03b < vs3:
                if not cnt03b:
                    continue
                tail3b = cnt03b
                t3b = t03b
                while t3b < sp1:
                    t3b += 1
                    cnt3b = bc((p3 - t_ones[t3b]) & highs)
                    if not cnt3b:
                        break
                    tail3b += cnt3b
                    if (t03b - 1) * 2 + tail3b + (sp1 - t3b) * cnt3b < vs3:
                        tail3b = -2
                        break
                    if (t03b - 1) * cnt03b + tail3b >= vs3:
                        tail3b = -1
                        break
                if tail3b == -2:
                    continue
                if tail3b >= 0:
                    if (t03b - 1) * 2 + tail3b < vs3:
                        continue
                    if (t03b - 1) * cnt03b + tail3b < vs3 and \
                            not gain_desc(p3, t03b, tail3b, 2, vs3):
                        continue
            for cm3b in elem_opts[bl(v3 & -v3) - 1]:
                w3b = v3 & cm3b
                if not w3b:
                    return True
                if bc(w3b) <= sp1:
                    e3b = bl(w3b & -w3b) - 1
                    if not w3b & nconf[e3b]:
                        for cm23b in elem_opts[e3b]:
                            if not w3b & cm23b:
                                return True
            continue
        return False

    def can4(u, us, packed, elem_opts=elem_opts, nconf=nconf,
             sp1=sp1, sp2=sp2, highs=highs, t_ones=t_ones,
             gain_desc=gain_desc, cache_get=cp_cache.get, ind_sum=ind_sum, sp3=sp3, bl=int.bit_length, bc=int.bit_count):
        if us <= 4:
            return True
        t04 = (us + 3) >> 2
        cnt04 = bc((packed - t_ones[t04]) & highs)
        if cnt04 < 4 and cnt04 * t04 < us:
            if not cnt04:
                return False
            tail4 = cnt04
            t4 = t04
            while t4 < sp1:
                t4 += 1
                cnt4 = bc((packed - t_ones[t4]) & highs)
                if not cnt4:
                    break
                tail4 += cnt4
                if (t04 - 1) * 4 + tail4 + (sp1 - t4) * cnt4 < us:
                    return False
                if (t04 - 1) * cnt04 + tail4 >= us:
                    tail4 = -1
                    break
            if tail4 >= 0:
                if (t04 - 1) * 4 + tail4 < us:
                    return False
                if (t04 - 1) * cnt04 + tail4 < us and \
                        not gain_desc(packed, t04, tail4, 4, us):
                    return False
        opts = elem_opts[bl(u & -u) - 1]
        for cm in opts:
            v = u & cm
            vs = bc(v)
            if vs > sp3:
                continue
            if vs <= 3:
                return True
            newly = u ^ v
            s = cache_get(newly)
            p = packed - (s if s is not None else ind_sum(newly))
            t03i = (vs + 2) // 3
            cnt03i = bc((p - t_ones[t03i]) & highs)
            if cnt03i < 3 and cnt03i * t03i < vs:
                if not cnt03i:
                    continue
                tail3i = cnt03i
                t3i = t03i
                while t3i < sp1:
                    t3i += 1
                    cnt3i = bc((p - t_ones[t3i]) & highs)
                    if not cnt3i:
                        break
                    tail3i += cnt3i
                    if (t03i - 1) * 3 + tail3i + (sp1 - t3i) * cnt3i < vs:
                        tail3i = -2
                        break
                    if (t03i - 1) * cnt03i + tail3i >= vs:
                        tail3i = -1
                        break
                if tail3i == -2:
                    continue
                if tail3i >= 0:
                    if (t03i - 1) * 3 + tail3i < vs:
                        continue
                    if (t03i - 1) * cnt03i + tail3i < vs and \
                            not gain_desc(p, t03i, tail3i, 3, vs):
                        continue
            for cm3i in elem_opts[bl(v & -v) - 1]:
                v3i = v & cm3i
                vs3i = bc(v3i)
                if vs3i > sp2:
                    continue
                if vs3i <= 2:
                    return True
                newly3i = v ^ v3i
                s3i = cache_get(newly3i)
                p3i = p - (s3i if s3i is not None else ind_sum(newly3i))
                t03ib = (vs3i + 1) >> 1
                cnt03ib = bc((p3i - t_ones[t03ib]) & highs)
                if cnt03ib < 2 and cnt03ib * t03ib < vs3i:
                    if not cnt03ib:
                        continue
                    tail3ib = cnt03ib
                    t3ib = t03ib
                    while t3ib < sp1:
                        t3ib += 1
                        cnt3ib = bc((p3i - t_ones[t3ib]) & highs)
                        if not cnt3ib:
                            break
                        tail3ib += cnt3ib
                        if (t03ib - 1) * 2 + tail3ib + (sp1 - t3ib) * cnt3ib < vs3i:
                            tail3ib = -2
                            break
                        if (t03ib - 1) * cnt03ib + tail3ib >= vs3i:
                            tail3ib = -1
                            break
                    if tail3ib == -2:
                        continue
                    if tail3ib >= 0:
                        if (t03ib - 1) * 2 + tail3ib < vs3i:
                            continue
                        if (t03ib - 1) * cnt03ib + tail3ib < vs3i and \
                                not gain_desc(p3i, t03ib, tail3ib, 2, vs3i):
                            continue
                for cm3ib in elem_opts[bl(v3i & -v3i) - 1]:
                    w3ib = v3i & cm3ib
                    if not w3ib:
                        return True
                    if bc(w3ib) <= sp1:
                        e3ib = bl(w3ib & -w3ib) - 1
                        if not w3ib & nconf[e3ib]:
                            for cm23ib in elem_opts[e3ib]:
                                if not w3ib & cm23ib:
                                    return True
                continue
            continue
        return False
    def can(u, r, us, packed, elem_opts=elem_opts,
             sp1=sp1, highs=highs, t_ones=t_ones,
             gain_desc=gain_desc, cache_get=cp_cache.get, ind_sum=ind_sum, sp=sp, can4=can4,
             ind=ind, width=width, bl=int.bit_length, bc=int.bit_count, can_ref=None):
        if r >= us:
            return True
        t04 = -(-us // r)
        cnt04 = bc((packed - t_ones[t04]) & highs)
        if cnt04 < r and cnt04 * t04 < us:
            if not cnt04:
                return False
            tail4 = cnt04
            t4 = t04
            while t4 < sp1:
                t4 += 1
                cnt4 = bc((packed - t_ones[t4]) & highs)
                if not cnt4:
                    break
                tail4 += cnt4
                if (t04 - 1) * r + tail4 + (sp1 - t4) * cnt4 < us:
                    return False
                if (t04 - 1) * cnt04 + tail4 >= us:
                    tail4 = -1
                    break
            if tail4 >= 0:
                if (t04 - 1) * r + tail4 < us:
                    return False
                if (t04 - 1) * cnt04 + tail4 < us and \
                        not gain_desc(packed, t04, tail4, r, us):
                    return False
        opts = elem_opts[bl(u & -u) - 1]
        spr = sp[r - 1]
        if r >= 6:
            # Dynamic branch element: among the 8 rarest residual
            # elements, branch on the one with fewest size-viable
            # options (gain >= us - sp[r-1]), counted with one SWAR
            # threshold over the packed gains.  packed is already
            # biased by +highs, so no |highs here.  Zero viable
            # options for any of them prunes the node.
            t = us - spr
            if 1 < t <= sp1:
                ind_shifted = ((packed - t_ones[t]) & highs) >> (width - 1)
                x = u
                best_cnt = 999
                for _ in range(8):
                    if not x:
                        break
                    b = x & -x
                    e = bl(b) - 1
                    cnt = bc(ind_shifted & ind[e])
                    if cnt < best_cnt:
                        best_cnt = cnt
                        opts = elem_opts[e]
                        if cnt <= 1:
                            break
                    x ^= b
                if best_cnt == 0:
                    return False
        # Sibling dominance (can is only entered with r >= 5): a
        # child residual that is a superset of an already-failed
        # sibling residual cannot be covered either, so skip it
        # without recursing.
        failed = []
        for cm in opts:
            v = u & cm
            vs = bc(v)
            if vs > spr:
                continue
            for f in failed:
                if v & f == f:
                    break
            else:
                newly = u ^ v
                s = cache_get(newly)
                p = packed - (s if s is not None else ind_sum(newly))
                if r == 5:
                    if can4(v, vs, p):
                        return True
                elif can_ref(v, r - 1, vs, p):
                    return True
                failed.append(v)
        return False
    can.__defaults__ = can.__defaults__[:-1] + (can,)

    # Cover-guided option ordering: try subsets from the greedy
    # cover first at every branch (stable sort keeps size-descending
    # order within each group).  Biggest single win in v_bound: the
    # feasible r=opt search is ~45-60% of total time and this steers
    # it toward a known near-optimal cover.
    if cover_cms is not None and ub - lb >= 2:
        for o in elem_opts[:12]:
            o.sort(key=cover_cms.__contains__, reverse=True)
    for r in range(lb, ub):
        if r == 1:
            ok = cover1(full)
        elif r == 2:
            ok = can2(full, U, packed0)
        elif r == 3:
            ok = can3(full, U, packed0)
        elif r == 4:
            ok = can4(full, U, packed0)
        else:
            ok = can(full, r, U, packed0)
        if ok:
            return forced + r
    return forced + ub


BIT = [1 << i for i in range(64)]
_GAIN_CACHE = {}
# All input numbers are <= 64 by spec; token->int table lookup is
# faster than int() and falls back for anything unexpected.
_TAB = {str(i).encode(): i for i in range(128)}


def solve(data):
    try:
        nums = list(map(_TAB.__getitem__, data.split()))
    except KeyError:
        nums = list(map(int, data.split()))
    if not nums:
        return ""
    out = []
    append = out.append
    bit = BIT
    it = iter(nums)
    nxt = it.__next__
    for _ in range(nxt()):
        U = nxt()
        M = nxt()
        masks = []
        union = 0
        ap = masks.append
        for _ in range(M):
            k = nxt()
            if k == 4:
                m = bit[nxt()] | bit[nxt()] | bit[nxt()] | bit[nxt()]
            elif k == 5:
                m = bit[nxt()] | bit[nxt()] | bit[nxt()] | bit[nxt()] | bit[nxt()]
            elif k == 6:
                m = bit[nxt()] | bit[nxt()] | bit[nxt()] | bit[nxt()] | bit[nxt()] | bit[nxt()]
            elif k == 3:
                m = bit[nxt()] | bit[nxt()] | bit[nxt()]
            elif k == 7:
                m = bit[nxt()] | bit[nxt()] | bit[nxt()] | bit[nxt()] | bit[nxt()] | bit[nxt()] | bit[nxt()]
            elif k == 8:
                m = bit[nxt()] | bit[nxt()] | bit[nxt()] | bit[nxt()] | bit[nxt()] | bit[nxt()] | bit[nxt()] | bit[nxt()]
            elif k == 2:
                m = bit[nxt()] | bit[nxt()]
            elif k == 1:
                m = bit[nxt()]
            else:
                m = 0
                for _ in range(k):
                    m |= bit[nxt()]
            ap(m)
            union |= m
        append(str(solve_instance(U, masks, union)))
    return "\n".join(out) + "\n"


def main():
    inp = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    if os.path.isdir(inp):
        names = os.listdir(inp)
        if names:
            name = names[0]
            with open(os.path.join(inp, name), "rb") as f:
                data = f.read()
            result = solve(data)
            out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
            os.makedirs(out_dir, exist_ok=True)
            out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
            with open(os.path.join(out_dir, out_name), "w") as f:
                f.write(result)
            return
    data = sys.stdin.buffer.read()
    sys.stdout.write(solve(data))


if __name__ == "__main__":
    main()
