import math
from typing import Iterable, List, Tuple, Optional


def logistic_exact(t_values: Iterable[float], r: float, K: float, P0: float) -> List[float]:
    if K <= 0:
        raise ValueError("K must be positive.")
    if r <= 0:
        raise ValueError("r must be positive.")
    if not (0 < P0 < K):
        raise ValueError("Require 0 < P0 < K.")

    a = (K - P0) / P0
    out = []
    for t in t_values:
        out.append(K / (1.0 + a * math.exp(-r * t)))
    return out


def logistic_euler(t0: float, t1: float, nsteps: int, r: float, K: float, P0: float) -> Tuple[List[float], List[float]]:
    if nsteps <= 0:
        raise ValueError("nsteps must be positive.")
    if t1 <= t0: 
        raise ValueError("t1 must be > t0.")
    if K <= 0:
        raise ValueError("K must be positive.")
    if r <= 0:
        raise ValueError("r must be positive.")
    if not (0 < P0 < K):
        raise ValueError("Require 0 < P0 < K.")

    dt = (t1 - t0) / nsteps
    t_list = [t0]
    p_list = [P0]

    P = P0
    t = t0
    for _ in range(nsteps):
        f = r * P * (1.0 - P / K)
        P = P + dt * f
        t = t + dt
        t_list.append(t)
        p_list.append(P)

    return t_list, p_list


def time_to_halfK_exact(r: float, K: float, P0: float) -> float:
    if K <= 0:
        raise ValueError("K must be positive.")
    if r <= 0:
        raise ValueError("r must be positive.")
    if not (0 < P0 < K):
        raise ValueError("Require 0 < P0 < K.")

    return (1.0 / r) * math.log((K - P0) / P0)


def time_to_halfK_from_euler(t_list: List[float], p_list: List[float], K: float) -> Optional[float]:
    index = 0.5 * K
    for i in range(len(p_list) - 1):
        p0, p1 = p_list[i], p_list[i + 1]

        if (p0 - index) == 0:
            return t_list[i]

        if (p0 < index <= p1) or (p0 > index >= p1):
            t0, t1 = t_list[i], t_list[i + 1]
            p = (p1 - p0)
            if p == 0:
                return t0
            function = (index - p0) / p
            return t0 + function * (t1 - t0)
    return None


if __name__ == "__main__":
    # Given number:
    r = 0.5
    K = 100.0
    P0 = 10.0
    t0, t1 = 0.0, 20.0
    nsteps = 200  

    # 1) evaluates P(t) for a list of time values.
    t_values = [0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20]
    p_exact = logistic_exact(t_values, r, K, P0)

    print("Exact P(t) values:")
    for t, p in zip(t_values, p_exact):
        print(f"t={t:>5.1f}, P(t)={p:>10.6f}")

    # 2) forward Euler
    t_list, p_list = logistic_euler(t0, t1, nsteps, r, K, P0)
    print("\nForward Euler done.")
    print(f"Final Euler value: t={t_list[-1]:.2f}, P={p_list[-1]:.6f}")

    # 3) time when the population hits K/2
    t_half_exact = time_to_halfK_exact(r, K, P0)
    t_half_euler = time_to_halfK_from_euler(t_list, p_list, K)

    print("\nTime when P hits K/2:")
    print(f"Exact   : t = {t_half_exact:.6f}")
    if t_half_euler is None:
        print("Euler   : did not hit K/2 within the time range.")
    else:
        print(f"Euler   : t ≈ {t_half_euler:.6f}")
