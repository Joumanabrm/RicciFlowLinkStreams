"""Utilitaires pour manipuler les intervalles temporels."""

def intervals_overlap(int1, int2):
    return max(int1[0], int2[0]) < min(int1[1], int2[1])


def merge_intervals(intervals):
    sorted_intervals = sorted(intervals)
    if not sorted_intervals:
        return []

    merged = [sorted_intervals[0]]
    for start, end in sorted_intervals[1:]:
        last_start, last_end = merged[-1]
        if start > last_end:
            merged.append((start, end))
        else:
            merged[-1] = (last_start, max(last_end, end))
    return merged


def drop_zero_length_intervals(tv_dict):
    out = {}
    for u, ivs in tv_dict.items():
        clean = [(b, e) for (b, e) in ivs if e > b]
        out[u] = merge_intervals(clean)
    return out


def intervals_total_length(intervals):
    return sum(e - b for b, e in intervals)


def intersect_two_interval_lists(A, B):
    i = j = 0
    out = []
    while i < len(A) and j < len(B):
        a1, a2 = A[i]
        b1, b2 = B[j]
        s = max(a1, b1)
        t = min(a2, b2)
        if s < t:
            out.append((s, t))
        if a2 <= b2:
            i += 1
        else:
            j += 1
    return out


def interval_length(interval):
    b, e = interval
    return max(0, e - b)


def intersect_intervals(I, J):
    b1, e1 = I
    b2, e2 = J
    b = max(b1, b2)
    e = min(e1, e2)
    return max(0, e - b)
