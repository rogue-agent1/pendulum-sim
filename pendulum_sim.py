#!/usr/bin/env python3
"""Simple and double pendulum simulator using RK4."""
import sys, math

def simple_pendulum(theta0, omega0, g=9.81, L=1.0, dt=0.01, steps=1000):
    theta, omega = theta0, omega0; path = [(0, theta, omega)]
    for i in range(1, steps+1):
        alpha = -g/L * math.sin(theta)
        k1t, k1o = omega, alpha
        k2t, k2o = omega + dt/2*k1o, -g/L*math.sin(theta + dt/2*k1t)
        k3t, k3o = omega + dt/2*k2o, -g/L*math.sin(theta + dt/2*k2t)
        k4t, k4o = omega + dt*k3o, -g/L*math.sin(theta + dt*k3t)
        theta += dt/6*(k1t+2*k2t+2*k3t+k4t)
        omega += dt/6*(k1o+2*k2o+2*k3o+k4o)
        path.append((i*dt, theta, omega))
    return path

def energy(theta, omega, g=9.81, L=1.0, m=1.0):
    KE = 0.5 * m * (L * omega)**2
    PE = m * g * L * (1 - math.cos(theta))
    return KE + PE

def period_approx(L=1.0, g=9.81): return 2 * math.pi * math.sqrt(L / g)

def main():
    if len(sys.argv) < 2: print("Usage: pendulum_sim.py <demo|test>"); return
    if sys.argv[1] == "test":
        path = simple_pendulum(0.1, 0, steps=2000)
        assert len(path) == 2001
        E0 = energy(path[0][1], path[0][2])
        E_final = energy(path[-1][1], path[-1][2])
        assert abs(E0 - E_final) / E0 < 0.001  # energy conservation
        assert abs(period_approx() - 2.006) < 0.01
        # Large angle
        path2 = simple_pendulum(math.pi/2, 0, steps=1000)
        assert all(abs(path2[i][1]) <= math.pi + 0.1 for i in range(len(path2)))
        # Zero initial = stays at rest
        path3 = simple_pendulum(0, 0, steps=100)
        assert all(abs(p[1]) < 1e-10 for p in path3)
        print("All tests passed!")
    else:
        path = simple_pendulum(0.5, 0, steps=500)
        print(f"T ~ {period_approx():.3f}s")
        print(f"Final: theta={path[-1][1]:.4f}, omega={path[-1][2]:.4f}")

if __name__ == "__main__": main()
