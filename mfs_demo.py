"""用同心球演示非接触电位逆解。只需 NumPy，所有数据均为合成数据。"""
import numpy as np


def sphere(n):
    """Fibonacci 球面采样，返回 n 个近似均匀分布的单位方向。"""
    k = np.arange(n)
    z = 1 - 2 * (k + 0.5) / n
    phi = np.pi * (3 - np.sqrt(5)) * k
    rho = np.sqrt(1 - z**2)
    return np.column_stack((rho * np.cos(phi), rho * np.sin(phi), z))


def harmonic(points, degree):
    """解析调和场，不用拟合时的点源模型生成观测。"""
    return ((points[:, 0] + 1j * points[:, 1]) ** degree).real


def kernel(points, sources):
    # 三维拉普拉斯方程基本解，比例常数并入虚源系数。
    return 1 / np.linalg.norm(points[:, None, :] - sources, axis=2)


def rms(values):
    return np.sqrt(np.mean(values**2))


def demo(relative_lambda=1e-3):
    wall = sphere(1024)
    sources = 1.4 * sphere(196)
    directions = sphere(128)
    wall_matrix = kernel(wall, sources)
    noise = np.random.default_rng(2026).normal(size=len(directions))
    noise *= 0.01 / rms(noise)  # 相同的噪声向量，腔壁真值 RMS 统一为 1。

    print("radius  degree  clean_RMS  wall_relative_L2")
    for radius in (0.50, 0.85):
        basket = radius * directions
        a = kernel(basket, sources)
        u, s, vt = np.linalg.svd(a, full_matrices=False)
        # 零阶 Tikhonov，最小化 ||a q - b||² + λ² ||q||²。
        lam = relative_lambda * s[0]
        weights = s / (s**2 + lam**2)
        for degree in (1, 6):
            field = harmonic(wall, degree)
            truth = field / rms(field)
            clean = harmonic(basket, degree) / rms(field)
            b = clean + noise
            q = vt.T @ (weights * (u.T @ b))
            estimate = wall_matrix @ q
            error = np.linalg.norm(estimate - truth) / np.linalg.norm(truth)
            print(f"{radius:6.2f}  {degree:6d}  {rms(clean):9.6f}  {error:16.4%}")


if __name__ == "__main__":
    demo()
