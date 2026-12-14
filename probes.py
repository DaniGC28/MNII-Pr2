import numpy as np
import matplotlib.pyplot as plt
import scipy.stats as ss

x=np.linspace(0, 1, 10**3)
f=ss.expon.pdf(x, loc=-1, scale=1)

plt.figure(figsize=(8,6))
plt.scatter(x, f)
plt.show()