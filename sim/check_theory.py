"""Численная проверка формул из theory/theory.md.

Интегрирует полные уравнения качения диска без проскальзывания (раздел 2)
и сравнивает с теорией:
  * стационар:  Omega^2 sin(alpha) = g / (gamma1 R)        (раздел 4)
  * сохранение энергии                                     (раздел 3)
  * частота нутации nu из раздела 6.
Запуск:  python sim/check_theory.py   (нужны numpy и scipy)
"""
import numpy as np
from scipy.integrate import solve_ivp

g, R, M = 9.81, 0.0375, 0.4


def check(gamma1, gamma3, a0, da=1e-4, T=0.3):
    I1, I3 = gamma1 * M * R**2, gamma3 * M * R**2
    W0 = np.sqrt(M * g * R / (I1 * np.sin(a0)))

    def rhs(t, y):
        a, ad, ph, phd, w3 = y
        s, c = np.sin(a), np.cos(a)
        add = -(s * phd * ((I3 + M * R**2) * w3 - I1 * phd * c) + M * g * R * c) / (I1 + M * R**2)
        phdd = (I3 * ad * w3 - 2 * I1 * phd * ad * c) / (I1 * s)
        w3d = M * R**2 * phd * ad * s / (I3 + M * R**2)
        return [ad, add, phd, phdd, w3d]

    def energy(y):
        a, ad, ph, phd, w3 = y
        s = np.sin(a)
        return (0.5 * M * R**2 * (w3**2 + ad**2)
                + 0.5 * (I1 * ad**2 + I1 * phd**2 * s**2 + I3 * w3**2) + M * g * R * s)

    sol = solve_ivp(rhs, (0, T), [a0 + da, 0, 0, W0, 0], rtol=1e-11, atol=1e-13,
                    dense_output=True, max_step=1e-4)
    t = np.linspace(0, T, 200001)
    a = sol.sol(t)[0]
    E = np.array([energy(sol.y[:, i]) for i in range(sol.y.shape[1])])
    x = a - a.mean()
    up = np.where(np.diff(np.sign(x)) > 0)[0]
    nu_sim = 2 * np.pi / np.mean(np.diff(t[up]))
    s, c = np.sin(a0), np.cos(a0)
    nu_th = np.sqrt(g * (3 * c * c / s + s / gamma1) / (R * (gamma1 + 1)))
    print(f"gamma1={gamma1:<4} alpha0={a0:.3f}  Omega0={W0:6.1f} rad/s  "
          f"dE/E={(E.max() - E.min()) / E[0]:.1e}  nu_sim={nu_sim:7.2f}  nu_th={nu_th:7.2f}  "
          f"nu/Omega={nu_sim / W0:.3f}")


if __name__ == "__main__":
    for a0 in (0.5, 0.2, 0.05):
        check(0.25, 0.5, a0)   # сплошной диск
    check(0.5, 1.0, 0.2)       # кольцо
