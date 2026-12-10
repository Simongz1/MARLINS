"""Speed vs distance after Y1 ahead drops from 1 to 0.75 (front first steady at f=1), and for a
front started from a seed directly in f=0.75. Windows of 5 cells."""
import sys, numpy as np, torch
sys.path.insert(0, ".")
torch.set_num_threads(4)
from surrogate import KineticsSurrogate

def trace(model, T, Y, r, dt, h, f_eff, n):
    t, p, Tf = [0.0], [float((Y[2] / f_eff).sum()) * h], []
    for k in range(n):
        T, Y = model.predict(T, Y, dt, h=h, rho=r)
        t.append((k + 1) * dt); p.append(float((Y[2] / f_eff).sum()) * h)
    return np.array(t), np.array(p), T, Y

def windows(t, p, h, start, w=5):
    out = []
    edges = p[0] + h * np.arange(0, 60, w)
    for a, b in zip(edges[:-1], edges[1:]):
        i = np.searchsorted(p, a); j = np.searchsorted(p, b)
        if j >= len(p) or j - i < 2: break
        out.append((b - a) / (t[j] - t[i]))
    return out

for name in ("v2", "v3"):
    model = KineticsSurrogate(f"../models/increment_surrogate_{name}.pt")
    h, dt, T0, rho, cells = 1000.0, 2.0, 700.0, 0.9, 120
    r = torch.full((cells,), rho)
    # A: steady at f=1 for 20 cells, then everything ahead -> 0.75
    T = torch.full((cells,), T0); Y = torch.zeros(3, cells); Y[0] = 1
    T[:2] = 3800; Y[0, :2] = 0; Y[2, :2] = 1
    for _ in range(int(20 * h / 110 / dt)):
        T, Y = model.predict(T, Y, dt, h=h, rho=r)
    ahead = Y[2] < 0.01
    Y[0, ahead] = 0.75
    f_eff = torch.where(ahead, torch.tensor(0.75), torch.tensor(1.0))
    t, p, T1, _ = trace(model, T, Y, r, dt, h, f_eff, int(80 * h / 60 / dt))
    print(f"{name} A (switch to 0.75 after steady f=1), m/s per 5 cells:", " ".join(f"{v:.0f}" for v in windows(t, p, h, 0)))
    # B: seed straight into f=0.75
    T = torch.full((cells,), T0); Y = torch.zeros(3, cells); Y[0] = 0.75
    T[:2] = 3800; Y[0, :2] = 0; Y[2, :2] = 0.75
    t, p, T2, Y2 = trace(model, T, Y, r, dt, h, 0.75, int(80 * h / 60 / dt))
    front = int((Y2[2] / 0.75 > 0.5).sum())
    print(f"{name} B (seed into 0.75),                m/s per 5 cells:", " ".join(f"{v:.0f}" for v in windows(t, p, h, 0)))
    print(f"   B burnt-side T near front: {T2[max(0, front - 6):front].numpy().round(0)}  ahead: {T2[front:front + 3].numpy().round(0)}")
print("fine FD: f=1 115.0 m/s, f=0.75 73.6 m/s (T0 700, rho 0.9)")
