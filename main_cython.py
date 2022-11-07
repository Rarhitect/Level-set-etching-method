from one_lib import etch
import time

ERR = 1e-15
sizefact = 1
size = sizefact * 50
Gamma = 3
material = [[[[1] for i in range(size)] for j in range(size)] for k in range(size)]

print("\n", '================ STARTING ===============', "\n")
program_start = time.time()
final_silicon = etch(material)

print("\n", '================= FINISH =================', "\n")
print("Total work: %s seconds" % (time.time() - program_start))