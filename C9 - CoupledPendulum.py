import LeapFrogCoupled
import numpy as np

g = 9.8
l = 3
k = 0.4
m1 = 2
m2 = 3


#Simplified case for coupled pendulums connected by a spring
def simple_coupled_1(t, x, x_prime, y, y_prime, y_double_prime):
    return -(g/l)*np.sin(x) - (k/m1) * (x - y)

def simple_coupled_2(t, x, x_prime, y, y_prime, y_double_prime):
    return -(g/l)*np.sin(y) - (k/m1) * (y - x)

simple = LeapFrogCoupled.LeapFrogCoupled(simple_coupled_1, 0.3, 0, 0, simple_coupled_2, 0, 0, 0, 30, 0.001)
simple.plot_against_time()

#Complicated case for coupled pendulums connected by ridgid lines
def complex_coupled_1(t, x, x_prime, y, y_prime, y_double_prime):
    return -(m1/(m1+m2))*(y_double_prime*np.cos(x-y) + (y_prime**2)*np.sin(x-y)) - g/l*np.sin(x)

def complex_coupled_2(t, y, y_prime, x, x_prime, x_double_prime):
    return -(x_double_prime*np.cos(x-y) - (x_prime**2)*np.sin(x-y)) -(g/l)*np.sin(y)

complicated = LeapFrogCoupled.LeapFrogCoupled(complex_coupled_1, 0.01, 0, 0, complex_coupled_2, 0, 0, 0, 30, 0.0001)
complicated.plot_against_time()