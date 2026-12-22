"""Exact graded-form identities for Soueres--Tsimpis. Run with python -B."""
from collections import defaultdict
from fractions import Fraction as Q
import os


def limit_process():
    if os.name == "nt":
        import ctypes
        from ctypes import wintypes
        kernel = ctypes.WinDLL("kernel32", use_last_error=True)
        kernel.GetCurrentProcess.restype = wintypes.HANDLE
        handle = wintypes.HANDLE(kernel.GetCurrentProcess())
        mask = ctypes.c_size_t()
        system = ctypes.c_size_t()
        assert kernel.GetProcessAffinityMask(handle, ctypes.byref(mask), ctypes.byref(system))
        one_cpu = mask.value & -mask.value
        assert kernel.SetProcessAffinityMask(handle, ctypes.c_size_t(one_cpu))
        assert kernel.SetPriorityClass(handle, 0x40)  # IDLE_PRIORITY_CLASS


# a: primitive, r: Euler remainder, A: electric correction, M: magnetic flux,
# E: magnetic Euler form, B: magnetic correction, X: anomaly eight-form.
degree = dict(a=3, r=4, A=4, M=7, E=8, F=4, C=3, B=7, X=8)
half = Q(1, 2)
diff = dict(a=[(1, 'A'), (-1, 'r')], C=[(1, 'F')],
            M=[(1, 'E'), (-half, 'FF')], B=[(1, 'X'), (-1, 'AF')])


def derivative(terms):
    output = []
    for coefficient, word in terms:
        sign = 1
        for index, symbol in enumerate(word):
            for factor, replacement in diff.get(symbol, []):
                output.append((sign * coefficient * factor,
                               word[:index] + replacement + word[index + 1:]))
            sign *= (-1) ** degree[symbol]
    return output


def canonical(terms):
    result = defaultdict(Q)
    for coefficient, word in terms:
        odd = [symbol for symbol in word if degree[symbol] % 2]
        if len(odd) != len(set(odd)):
            continue
        inversions = sum(left > right for i, left in enumerate(odd) for right in odd[i+1:])
        result[''.join(sorted(word))] += (-1) ** inversions * coefficient
    return {word: value for word, value in result.items() if value}


def check(label, left, right, stationary=False):
    def reduce(terms):
        if stationary:
            terms = [(v, w) for v, w in terms if 'E' not in w and 'r' not in w]
        return canonical(terms)
    assert reduce(left) == reduce(right), label
    print('PASS', label)


def main():
    limit_process()
    page = [(1, 'M'), (half, 'FC')]
    density = [(1, 'AM'), (half, 'AFC')]
    current = [(1, 'aM'), (half, 'aFC')]
    remainders = [(1, 'aE'), (1, 'rM'), (half, 'rFC')]
    check('Page differential equals the magnetic Euler form', derivative(page), [(1, 'E')])
    check('4.13, derivative of Z', derivative([(half, 'AFC')]), [(half, 'AFF')])
    check('4.14, derivative of K', derivative([(-1, 'MA')]), [(half, 'AFF')], True)
    check('4.15, full local identity with both Euler remainders', density,
          derivative(current) + remainders)
    check('4.15, closed superform in the Bianchi algebra', derivative(density), [], True)
    check('4.7, anomaly Weil primitive', derivative([(1, 'BF'), (-2, 'MA')]),
          [(1, 'XF')], True)
    # For this identity alone reinterpret E as the full source ell^6 X8.
    check('4.31, full Bianchi transgression', derivative([(1, 'MF')]),
          [(1, 'EF'), (-half, 'FFF')])
    check('4.32, primitive in the full Bianchi algebra', derivative([(1, 'MC')]),
          [(1, 'EC'), (-half, 'FFC'), (-1, 'MF')])


if __name__ == '__main__':
    main()
