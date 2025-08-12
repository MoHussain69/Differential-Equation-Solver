import LeapFrog
import numpy as np

import Pendulum


g = 9.8
m = 2
l = 3

a = 1
b = 0.2


def damped_pendulum(t, x, x_prime):
    #This is a pendulum that has damping included
    return -(g/l)*np.sin(x) - b * x_prime

def damped_driven_pendulum(t, x, x_prime):
    #This is a pendulum that has both damping and is driven
    return -(g/l)*np.sin(x) - b * x_prime + a*np.cos(t)

#Plotting damped pendulum
damped = LeapFrog.LeapFrog(damped_pendulum, np.pi/2, 0.2, 60)
damped.plot_against_time()

#Plotting damped driven pendulum
driven = LeapFrog.LeapFrog(damped_driven_pendulum, np.pi/2, 0.2, 100, 0.05)
driven.plot_against_time()

#Animating both pendulums 
damped_animated = Pendulum.Pendulum(damped.integrate_equation()[0], 0).single_pendulum_animation()
driven_animated = Pendulum.Pendulum(driven.integrate_equation()[0], 0).single_pendulum_animation()