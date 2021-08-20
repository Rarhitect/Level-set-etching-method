import math
import matplotlib.pyplot as plt
import numpy as np

def v(x, y, r1, r2):
    return (x-y)/x * r1 + y/x * r2

def v_1(x, y):
    return v(x, y, 30, 0.5)

def v_2(x, y):
    return v(x, y, 24, 0.5)

# Data for plotting
t1 = np.arange(0.0, np.pi/4, 0.01)
t2 = np.arange(np.pi/4, np.pi/2, 0.01)
s1 = v_1(np.cos(t1), np.sin(t1))
s2 = v_2(np.cos(np.pi/2 - t2), np.sin(np.pi/2 - t2))

t = np.concatenate((t1, t2))
s = np.concatenate((s1, s2))

q = s * np.cos(t)
p = s * np.sin(t)

fig, ax = plt.subplots()
ax.plot(q, p)

ax.set(xlabel='Angle', ylabel='Etch rate',
       title='About as simple as it gets, folks')
ax.grid()

fig.savefig("test.png")
plt.show()

