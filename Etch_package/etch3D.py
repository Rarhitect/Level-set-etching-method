import numpy as np
import copy
import math
import json
import csv
from plotting3D import *
from numerics3D import *
from initialise3D import *
from PIL import Image
import matplotlib.pyplot as plt
import time
from operator import itemgetter

ERR = 1e-15
sizefact = 1
size = sizefact * 50
Gamma = 3
material = [[[[1] for i in range(size)] for j in range(size)] for k in range(size)]

edge = gen_edges()
# print(edge)
# heatmap(edge, "edge.png")
initialise(material, edge)
heatmap(material, "initial_silicon.png")