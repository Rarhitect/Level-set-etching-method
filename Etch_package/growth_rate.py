import numpy as np
from numpy import linalg as LA

def reflection(facet, r):
    scalar = np.dot(facet, r)
    if scalar >= 0:
        r_n = (scalar / LA.norm(facet)) * (facet / LA.norm(facet))
        r_ref = r - 2 * r_n
        return r_ref
    else:
        r_n = (abs(scalar) / LA.norm(facet)) * (facet / LA.norm(facet))
        r_ref = r + 2 * r_n
        return r_ref

def rotation(axis, angle, r, fold=1):
    angle *= -1.
    theta = fold * angle
    axis = axis / LA.norm(axis)
    x = axis[0]
    y = axis[1]
    z = axis[2]

    r = np.array(r)

    R_matrix = np.array([[np.cos(theta) + (1 - np.cos(theta)) * (x ** 2),
                          (1 - np.cos(theta)) * x * y - np.sin(theta) * z,
                          (1 - np.cos(theta)) * x * z + np.sin(theta) * y],
                         [(1 - np.cos(theta)) * y * x + np.sin(theta) * z,
                          np.cos(theta) + (1 - np.cos(theta)) * (y ** 2),
                          (1 - np.cos(theta)) * y * z - np.sin(theta) * x],
                         [(1 - np.cos(theta)) * z * x - np.sin(theta) * y,
                          (1 - np.cos(theta)) * z * y + np.sin(theta) * x,
                          np.cos(theta) + (1 - np.cos(theta)) * (z ** 2)]])

    r_rotated = r.dot(R_matrix)

    return r_rotated


def angles_refresh(n):
    theta = np.arccos(n[2])
    if abs(np.sin(theta)) <= 1e-7:
        phi = 0.0
    else:
        if (n[0] >= 0 and n[1] > 0): # first quarter
            phi = np.arcsin(n[1] / (np.sin(theta)+1e-6))
        elif(n[0] < 0 and n[1] <= 0): # third quarter
            phi = np.arcsin(- n[1] /(np.sin(theta)+1e-6)) + np.pi
        elif(n[0] >= 0 and n[1] < 0): # fourth quarter
            phi = np.arcsin(n[1] / (np.sin(theta)+1e-6)) + 2*np.pi
        else: # second quarter
            phi = np.arccos(n[0]/(np.sin(theta)+1e-6))
    # print(n, phi/np.pi * 180, theta/np.pi * 180)
    return phi, theta

def if_A(n):
    phi, theta = angles_refresh(n)
    phi =  phi-2*np.pi if phi>np.pi else phi
    # print(n, phi/np.pi * 180, theta/np.pi * 180)
    # print((- np.pi*theta)/(4*np.arccos(1/np.sqrt(3))) /np.pi * 180)
    # print(( np.pi / 4 - 4 / np.pi * (np.arccos(1 / np.sqrt(3)) - np.pi / 4) * phi)/ np.pi * 180)


    if (phi <= 0 and phi >= (- np.pi*theta)/(4*np.arccos(1/np.sqrt(3))) and theta <= (
            np.pi / 4 - 4 / np.pi * (np.arccos(1 / np.sqrt(3)) - np.pi / 4) * phi)):
        return True
    else:
        return False

def if_B(n):
    phi, theta = angles_refresh(n)
    phi =  phi-2*np.pi if phi>np.pi else phi
    if (phi >= 0 and phi <= (np.pi*theta)/(4*np.arccos(1/np.sqrt(3))) and theta <= (
            np.pi / 4 + 4 / np.pi * (np.arccos(1 / np.sqrt(3)) - np.pi / 4) * phi)):
        return True
    else:
        return False

def if_c(n):
    phi, theta = angles_refresh(n)
    phi =  phi-2*np.pi if phi>np.pi else phi
    if (phi <= 0 and theta <= (np.pi / 2 - 4 / np.pi * (np.arccos(1 / np.sqrt(3)) - np.pi / 2) * phi) and theta >= (
            np.pi / 4 - 4 / np.pi * (np.arccos(1 / np.sqrt(3)) - np.pi / 4) * phi)):
        return True
    else:
        return False

def if_d(n):
    phi, theta = angles_refresh(n)
    phi =  phi-2*np.pi if phi>np.pi else phi

    if (phi >= 0 and theta <= (np.pi / 2 + 4 / np.pi * (np.arccos(1 / np.sqrt(3)) - np.pi / 2) * phi) and theta >= (
            np.pi / 4 + 4 / np.pi * (np.arccos(1 / np.sqrt(3)) - np.pi / 4) * phi)):
        return True
    else:
        return False

def if_e(n):
    phi, theta = angles_refresh(n)
    phi =  phi-2*np.pi if phi>np.pi else phi

    if (theta <= np.pi / 2 and phi >= -np.pi / 4 and theta >= (
            np.pi / 2 - 4 / np.pi * (np.arccos(1 / np.sqrt(3)) - np.pi / 2) * phi)):
        return True
    else:
        return False

def if_f(n):
    phi, theta = angles_refresh(n)
    phi =  phi-2*np.pi if phi>np.pi else phi

    if (theta <= np.pi / 2 and phi <= np.pi / 4 and theta >= (
            np.pi / 2 + 4 / np.pi * (np.arccos(1 / np.sqrt(3)) - np.pi / 2) * phi)):
        return True
    else:
        return False


def symmetry(n):
    pi = np.pi
    phi, theta = angles_refresh(n)
    nret = n

    # print("0: ",phi / np.pi * 180, theta / np.pi * 180)
    if (phi >= (3 * pi / 4) and phi <= (7 * pi / 4)):
        nret = reflection([-1, -1, 0], nret)
        # print("1: ",phi/np.pi * 180, theta/np.pi * 180)
        phi, theta = angles_refresh(nret)
        # print("2: ",phi / np.pi * 180, theta / np.pi * 180)

    # print(phi / np.pi * 180, theta / np.pi * 180)
    if (phi >= (pi / 4) and phi <= (3 * pi / 4)):
        nret = reflection([1, -1, 0], nret)
        # print(phi / np.pi * 180, theta / np.pi * 180)
        phi, theta = angles_refresh(nret)
        # print("3: ",phi / np.pi * 180, theta / np.pi * 180)

    # print(phi / np.pi * 180, theta / np.pi * 180)
    if theta >= (pi / 2):
        nret = rotation([1, 0, 0], pi, nret)
        # print(phi / np.pi * 180, theta / np.pi * 180)
        # print("4: ",phi / np.pi * 180, theta / np.pi * 180)

    if if_f(nret) == True:
        # print("I am in f-triangle")
        nret = rotation([1, 1, 1], 4 * pi / 3, nret)
        # print("if_A(n) :" + str(if_A(nret)))
        # print("if_B(n) :" + str(if_B(nret)))
        return nret
    elif if_e(nret) == True:
        # print("I am in e-triangle")
        nret = rotation([1, 0, 0], pi, nret)
        nret = rotation([1, 1, 1], 4 * pi / 3, nret)
        # print("if_A(nret) :" + str(if_A(nret)))
        # print("if_B(nret) :" + str(if_B(nret)))
        return nret
    elif (if_c(nret) == True or if_d(nret) == True):
        # print("I am in c or d -triangle")
        nret = reflection([1, -1, 0], nret)
        nret = rotation([1, 1, 1], 2 * pi / 3, nret)
        # print("if_A(nret) :" + str(if_A(nret)))
        # print("if_B(nret) :" + str(if_B(nret)))
        return nret
    else:
        return nret

vel = 1.0 / 3600

R100 = 5.1 * vel # micrometers/sec
R110 = 9.78 * vel # micrometers/sec
R111 = 6.0 * vel # micrometers/sec
R1_11 = 3.36 * vel # micrometers/sec
R001 = 5.1 * vel # micrometers/sec
R101 = 9.78 * vel # micrometers/sec

def growth_rate(n_F):
    if if_A(n_F) == True:
        # print("I AM NOT A ZERO FUNCTION")
        v1 = [0 / LA.norm([0, 0, 1]), 0 / LA.norm([0, 0, 1]), 1 / LA.norm([0, 0, 1])]
        v2 = [1 / LA.norm([1, -1, 1]), -1 / LA.norm([1, -1, 1]), 1 / LA.norm([1, -1, 1])]
        v3 = [1 / LA.norm([1, 0, 1]), 0 / LA.norm([1, 0, 1]), 1 / LA.norm([1, 0, 1])]
        R1 = R100
        R2 = R1_11
        R3 = R110
    elif if_B(n_F) == True:
        # print("I AM NOT A ZERO FUNCTION")
        v1 = [0 / LA.norm([0, 0, 1]), 0 / LA.norm([0, 0, 1]), 1 / LA.norm([0, 0, 1])]
        v2 = [1 / LA.norm([1, 0, 1]), 0 / LA.norm([1, 0, 1]), 1 / LA.norm([1, 0, 1])]
        v3 = [1 / LA.norm([1, 1, 1]), 1 / LA.norm([1, 1, 1]), 1 / LA.norm([1, 1, 1])]
        R1 = R100
        R2 = R110
        R3 = R111
    else:
        # print("i am zero")
        v1 = [0, 0, 0]
        v2 = [0, 0, 0]
        v3 = [0, 0, 0]
        R1 = 0.0
        R2 = 0.0
        R3 = 0.0

    K1 = [np.dot(n_F, np.cross(v2, v3)), np.dot(n_F, np.cross(v3, v1)), np.dot(n_F, np.cross(v1, v2))]
    K2 = [np.dot(v1, np.cross(v2, v3)), np.dot(v2, np.cross(v3, v1)), np.dot(v3, np.cross(v1, v2))]

    b = [K1[0] / (K2[0] + 1e-10), K1[1] / (K2[1] + 1e-10), K1[2] / (K2[2] + 1e-10)]

    numerator = b[0] * R1 + b[1] * R2 + b[2] * R3
    denominator = b[0] + b[1] + b[2] + 1e-6

    V = numerator/denominator

    return V

# print(reflection([0,1,0], [0,2,1]))
# print(symmetry([1,0,1]))
# print(rotation([0,1,0], np.pi/2, [1,0,0]))
# print(symmetry([-1,-1,-1]/LA.norm([-1,-1,-1])))
# print(angles_refresh(reflection([-1,-1,0], [-1,-1,-1]/LA.norm([-1,-1,-1]))))
# print(if_A(symmetry([-1/np.sqrt(3),-1/np.sqrt(3), -1/np.sqrt(3)])), if_B(symmetry([-1/np.sqrt(3),-1/np.sqrt(3), -1/np.sqrt(3)])))