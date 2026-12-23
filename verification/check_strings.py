"""Check all marked strings at the indicated even lengths, independently of matrices."""
from itertools import product


def marks(s):
    """Use one-based bond indices."""
    return [k for k in range(1, len(s)) if s[k-1:k+1] == "01"]


def cleanup(s, k):
    if k % 2 == 0:
        yield s[:k-1] + "11" + s[k+1:], 2
    else:
        if k == 1:
            yield "00" + s[2:], 2
        else:
            yield s[:k-3] + "0100" + s[k+1:], 2
        if s[k+1:k+2] == "1":
            yield s[:k-1] + "111" + s[k+2:], 4


def probes(s):
    for j in range(1, len(s)+1):
        if j % 2:
            if ("11"+s[:j-1])[-2:] == "11" and s[j] == "0":
                yield j, j, s[:j-1]+"01"+s[j+1:]
        elif s[j-2] == "1" and (s[j:]+"00")[:2] == "00":
            yield j, j-1, s[:j-2]+"01"+s[j:]


def rightmost(s):
    return 1 + s.rfind("01")


def check(n):
    path = {"1"*j+"0"*(n-j) for j in range(n+1)}
    returns = {"1"*(k-1)+"01"+"0"*(n-k-1) for k in range(1,n,2)}
    worst, most = -10*n, 0
    for bits in product("01", repeat=n):
        s = "".join(bits)
        v = rightmost(s)
        old = marks(s)
        drift = 0
        count = 0
        for k in old:
            for t, rate in cleanup(s, k):
                if s in returns:
                    assert t in returns | path and rightmost(t) == max(0, v-2)
                    assert rate == 2
                    count += 1
                drift += rate*(rightmost(t)-v)
        assert count == int(s in returns)
        if v:
            worst = max(worst, drift)
            assert drift <= -2
        raised = 0
        for j, k, t in probes(s):
            assert s not in returns
            if s in path:
                assert t in returns
            flipped = s[:j-1] + str(1-int(s[j-1])) + s[j:]
            assert marks(flipped) == old
            assert set(marks(t)) <= set(old) | {k}
            raised += k > v
        most = max(most, raised)
        assert raised <= 2
    print(n, 2**n, worst, most)


if __name__ == "__main__":
    print("n, strings, largest marked cleanup drift, most eligible probes right of last mark")
    for n in range(2, 17, 2):
        check(n)
    print("Strings tested:", sum(2**n for n in range(2,17,2)))
