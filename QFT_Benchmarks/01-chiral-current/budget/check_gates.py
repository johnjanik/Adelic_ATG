"""Check the conditional source encoder on the primary holdout grid.

Run with OPENBLAS_NUM_THREADS=1 python3 -B check_gates.py.  No saved counts,
scores or detector calibrations are used.  Heights here are local dyadic
entry heights.  The cut groups the realified data versus all four flag qubits.
"""
from math import gcd, isqrt

import numpy as np

import experiment as exp
import holdout


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def four_squares(n):
    """Return exact integer witnesses for a positive defect.

    Remove squares of 2. Choose the largest first coordinate whose remainder
    is neither divisible by 4 nor 7 mod 8. Such a coordinate exists since
    the reduced n is not divisible by 4 (use 0 or 1). Legendre's theorem
    then leaves just three squares to find. Check each witness explicitly.
    """
    require(n > 0, "need positive defect for the rank-two test")
    scale = 1
    while n % 4 == 0:
        scale *= 2
        n //= 4
    t = isqrt(n)
    while (n - t*t) % 8 in (0, 4, 7):
        t -= 1
    r = n - t*t
    for u in range(isqrt(r), -1, -1):
        rem = r - u*u
        for v in range(isqrt(rem), -1, -1):
            w = isqrt(rem - v*v)
            if w*w + v*v == rem:
                return tuple(scale*z for z in (t, u, v, w))
    raise AssertionError("three-square search failed")


I = np.eye(2, dtype=np.int64)
X = I[::-1]
Z = np.diag([1, -1]).astype(np.int64)
iY = Z @ X
IF = np.eye(16, dtype=np.int64)
J = np.eye(32, dtype=np.int64)


def flags():
    generators = []
    for r in range(4):
        g = np.array([[1]], dtype=np.int64)
        for j in range(4):
            g = np.kron(g, Z if j < r else X if j == r else I)
        require(np.array_equal(g, g.T) and np.array_equal(g @ g, IF),
                "flag is not a Hermitian involution")
        require(g[0, 0] == 0 and g[1 << (3-r), 0] == 1, "failure flag")
        for other in generators:
            require(not np.any(g @ other + other @ g), "anticommutator")
        generators.append(g)
    return np.array(generators)


def check_matrix(h, a, x, y, witness, q, p, means, generators):
    """Test the full 32-dimensional dilation, success and Y, −X readouts."""
    gamma = sum(c*g for c, g in zip(witness, generators))
    # U=(R+iS)/h.  Entries fit in 18 bits and Gram sums in 42 bits.
    # The terms in S use X and Z on the data. Y already enters R via iY.
    R = np.kron(a*I + y*iY, IF)
    S = np.kron(x*X, IF) + np.kron(Z, gamma)
    require(np.array_equal(R.T @ R + S.T @ S, h*h*J), "real Gram")
    require(np.array_equal(R.T @ S, S.T @ R), "imaginary Gram")
    for r, t in enumerate(witness):
        row = 1 << (3-r)
        require(not R[row::16, ::16].any() and
                np.array_equal(S[row::16, ::16], t*Z), "failure block")
    # The exact rank is two by independence of I and gamma on the flags
    # and of K and iZ on the data. Cross-check by flattening the real lift.
    real = np.block([[R, -S], [S, R]])
    flat = real.reshape(4, 16, 4, 16).transpose(0, 2, 1, 3).reshape(16, 256)
    require(np.linalg.matrix_rank(flat) == 2, "realified cut rank")
    actual = exp.BITS - (gcd(h, a, x, y, *witness).bit_length()-1)
    require(gcd(h, *(int(i) for i in np.unique(real))) == h >> actual,
            "realified dyadic height")
    # Rational Q from octave and bin, independent of tanh(pi*k).
    K = (R[::16, ::16] + 1j*S[::16, ::16])/h
    rho = np.diag([q, 1.])/(q+1.)
    out = K @ rho @ K.conj().T
    prob = np.trace(out).real
    require(abs(prob-p) < 2.e-15, "success probability")
    for setting, mean in zip((-1j*iY, -X), means):
        yes = np.trace(((I+setting)/2) @ out).real/prob
        require(abs(yes-(1+mean)/2) < 2.e-15, "conditional readout")


def main():
    require((exp.BITS, exp.B, exp.J) == (18, 8, 36), "primary grid")
    h = 1 << exp.BITS
    a = 3*h//4
    spectra = holdout.spectrum(exp.K)
    p, means = exp.program(spectra)
    # Recover the integer program independently using sinc/cos rather than
    # the compiler's tangent. Source magnitude and phase both come from the spectrum.
    b = np.sqrt(exp.WEIGHT*exp.K/np.tanh(np.pi*exp.K))*spectra
    amp = a*b*np.sinc(np.abs(b)/np.pi)/np.cos(np.abs(b))
    xx = np.rint(amp.real).astype(np.int64)
    yy = np.rint(amp.imag).astype(np.int64)
    require(p.shape == (20, 288) and means.shape == (20, 288, 2), "shape")
    defects = h*h - a*a - xx*xx - yy*yy
    require(np.all(defects > 0), "invalid contraction")
    require(np.max(np.abs(p - (1-defects/(h*h)))) < 5.e-16, "compiled p")
    require(np.max(np.abs(means[..., 0] + 1j*means[..., 1]
                          - 1.5*exp.POL*(xx+1j*yy)/(h*p))) < 2.e-15,
            "compiled signs")
    generators = flags()
    heights = []
    checked = 0
    for i, index in np.ndindex(p.shape):
        d = int(defects[i, index])
        x, y = int(xx[i, index]), int(yy[i, index])
        witness = four_squares(d)
        require(sum(u*u for u in witness) == d, "four squares")
        heights.append(exp.BITS - (gcd(h, a, x, y, *witness).bit_length()-1))
        if (i, index) == (0, 0):
            print(f"First label: h={h}, a={a}, x={x}, y={y}")
            print(f"Defect {d} = " + " + ".join(f"{t}^2" for t in witness))
        # Explicit gates on every source, all bins in first and last octaves,
        # plus one additional bin in each intermediate octave.
        j, r = divmod(index, exp.B)
        if j in (0, exp.J-1) or r == (j+i) % exp.B:
            q = (1 << j)*(17+2*r)/16
            check_matrix(h, a, x, y, witness, q, p[i, index],
                         means[i, index], generators)
            checked += 1
    print(f"All {p.size} defects positive with verified four-square witnesses.")
    print(f"Dyadic encoder heights in this realization: {min(heights)} to {max(heights)}.")
    print(f"{checked} full gates passed exact integer Gram and failure checks.")
    print("Realified data vs four flags: rank 2. All tested Y and -X probabilities agree.")


if __name__ == "__main__":
    main()
