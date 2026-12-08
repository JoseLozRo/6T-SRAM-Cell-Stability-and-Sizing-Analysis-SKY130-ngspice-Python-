from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

HERE = Path(__file__).parent
S2 = np.sqrt(2)


def snm_from_vtc(x, fx):
    """Largest-square SNM of a symmetric cell whose half-cell VTC is fx(x).

    Curve A is (x, fx). Curve B is its mirror (fx, x).
    Rotate 45 degrees: u along the anti-diagonal, v along the diagonal.
    The gap in v between the curves equals the square's diagonal,
    so side = gap / sqrt(2).
    """
    uA = (x - fx) / S2
    vA = (x + fx) / S2
    uB = -uA
    vB = vA
    uB, vB = uB[::-1], vB[::-1]          # increasing u for interpolation
    lo, hi = max(uA.min(), uB.min()), min(uA.max(), uB.max())
    u = np.linspace(lo, hi, 4000)
    d = np.interp(u, uA, vA) - np.interp(u, uB, vB)
    lobe_pos = d.max() / S2
    lobe_neg = -d.min() / S2
    return min(lobe_pos, lobe_neg), lobe_pos, lobe_neg


def self_test():
    # A very sharp ideal inverter with threshold VDD/2 should give SNM ~ VDD/2.
    vdd = 1.8
    x = np.linspace(0, vdd, 721)
    fx = vdd / 2 * (1 - np.tanh(400 * (x - vdd / 2)))
    s, _, _ = snm_from_vtc(x, fx)
    print(f"self-test: SNM = {s:.3f} V (expect close to {vdd/2:.2f})")
    assert abs(s - vdd / 2) < 0.03, "SNM extraction failed its self-test"


def run(name):
    d = np.loadtxt(HERE / f"snm_{name}.txt")
    x, fx = d[:, 0], d[:, 1]
    s, a, b = snm_from_vtc(x, fx)
    print(f"{name}: SNM = {s*1000:.0f} mV  (lobes: {a*1000:.0f} / {b*1000:.0f} mV)")
    plt.figure(figsize=(5, 5))
    plt.plot(x, fx, label="half-cell VTC")
    plt.plot(fx, x, label="mirror")
    plt.xlabel("V(QB) (V)")
    plt.ylabel("V(Q) (V)")
    plt.title(f"SKY130 6T {name} butterfly, SNM = {s*1000:.0f} mV")
    plt.gca().set_aspect("equal")
    plt.grid(alpha=0.3)
    plt.legend()
    plt.savefig(HERE / f"butterfly_{name}.png", dpi=150)
    return s


if __name__ == "__main__":
    self_test()
    run("hold")
    run("read")
    plt.show()
