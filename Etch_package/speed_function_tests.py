import math
import matplotlib.pyplot as plt
import numpy as np

r11 = 1.0
r10 = 7.0
r31 = 10.5

def R(x, y, basis):
    if basis == 1:
        return 1/x * ((x-3*y) * r10 + 3*y * r31)
    elif basis == 2:
        return 1/x * ((3*y-x)/2 * r10 + 3/2*(x-y) * r31)

# Data for plotting
t1 = np.arange(0.0, np.arctan(1/3), 0.01)
t2 = np.arange(np.arctan(1/3), np.pi/4, 0.01)
t3 = np.arange(np.pi/4, np.pi/4 + np.arctan(1/3), 0.01)
t4 = np.arange(np.pi/4 + np.arctan(1/3), np.pi/2, 0.01)
s1 = R(np.cos(t1), np.sin(t1), 1)
s2 = R(np.cos(t2), np.sin(t2), 2)
s3 = R(np.cos(t3-np.pi/4), np.sin(t3-np.pi/4), 1)
s4 = R(np.cos(t4-np.pi/4), np.sin(t4-np.pi/4), 2)

t = np.concatenate((t1, t2, t3, t4))
s = np.concatenate((s1, s2, s3, s4))

q = s * np.cos(t)
p = s * np.sin(t)

fig, ax = plt.subplots()
ax.plot(q, p)

ax.set(xlabel='Etch rate', ylabel='Etch rate',
       title='Direction diagram')
ax.grid()

fig.savefig("speed_function.png")
plt.show()