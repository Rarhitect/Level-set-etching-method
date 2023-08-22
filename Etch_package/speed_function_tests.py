import matplotlib.pyplot as plt
import numpy as np

def v(x, y, r1, r2):
    return (x-y)/x * r1 + y/x * r2

def v_1(x, y):
    return v(x, y, 1.487, 1.107)

def v_2(x, y):
    return v(x, y, 4.085, 1.107)

# Data for plotting
t1 = np.arange(0.0, np.pi/4, 0.01)
t2 = np.arange(np.pi/4, np.pi/2, 0.01)
t3 = np.arange(np.pi/2, 3*np.pi/4, 0.01)
t4 = np.arange(3*np.pi/4, np.pi, 0.01)
t5 = np.arange(np.pi, 5/4*np.pi, 0.01)
t6 = np.arange(5/4*np.pi, 6/4*np.pi, 0.01)
t7 = np.arange(6/4*np.pi, 7/4*np.pi, 0.01)
t8 = np.arange(7/4*np.pi, 8/4*np.pi, 0.01)
s1 = v_2(np.cos(t1), np.sin(t1))
s2 = v_1(np.cos(np.pi/2 - t2), np.sin(np.pi/2 - t2))
s3 = v_1(np.cos(t3 - np.pi/2), np.sin(t3 - np.pi/2))
s4 = v_2(np.cos(np.pi - t4), np.sin(np.pi - t4))
s5 = v_2(np.cos(t5), np.sin(t5))
s6 = v_1(np.cos(3*np.pi/2 - t6), np.sin(3*np.pi/2 - t6))
s7 = v_1(np.cos(t7 - 3*np.pi/2), np.sin(t7 - 3*np.pi/2))
s8 = v_2(np.cos(2*np.pi - t8), np.sin(2*np.pi - t8))

t = np.concatenate((t1, t2, t3, t4, t5, t6, t7, t8))
s = np.concatenate((s1, s2, s3, s4, s5, s6, s7, s8))

q = s * np.cos(t)
p = s * np.sin(t)

fig, ax = plt.subplots()
ax.plot(q, p)

ax.set(xlabel='Growth rate, $\mu$m/h', ylabel='Growth rate, $\mu$m/h',
       title='Growth rate direction diagram corresponding to 0.59$\%$ CH$_4$ fraction')
ax.grid()



fig.savefig("DIAMOND diag.png")
plt.show()