from fractions import Fraction as F
K=F(38330585327428456142403,20); O=F(-545146102434538042914176,5)
print("K/O =",K/O, K/O==F(-9,512))
print("O*(-9/512)-K =",O*F(-9,512)-K)
n=545146102434538042914176
print(n%512, n.bit_length(), (38330585327428456142403).bit_length())
from sympy import factorint
print(factorint(n)); print(factorint(38330585327428456142403))
