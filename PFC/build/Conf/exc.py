import numpy as np
import matplotlib.pyplot as plt

a, b, c = 8, 0.01, 2
x = np.linspace(-15, 15, 1000)
numerator = 2 * b * c**3 * x**3
denominator = ( (a**2 - x**2)**2 + c**2 * x**2 )**2
f = numerator / denominator

plt.plot(x, f, 'b-', label=r"$f(x)=\frac{0.16x^3}{[(64-x^2)^2+4x^2]^2}$")
plt.axhline(0, color='gray', lw=0.5)
plt.axvline(0, color='gray', lw=0.5)
plt.xlabel("x")
plt.ylabel("f(x)")
plt.legend()
plt.ylim(-0.002, 0.002)  # 限制y轴范围以显示极值
plt.grid(True)
plt.show()

