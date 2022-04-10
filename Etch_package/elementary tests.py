dictionary = {-3: 'a', -2: 'b', -1: 'c', 0: 'd', 1: 'e', 2: 'f', 3: 'g'}

keys = [key for key in dictionary]
print(keys)

for k in range(-1, min(keys) - 1, -1):
    print(k)