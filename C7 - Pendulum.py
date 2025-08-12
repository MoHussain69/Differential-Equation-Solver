import numpy as np
import matplotlib.pyplot as plt

from matplotlib import animation

import LeapFrogCoupled
import LeapFrog



class Pendulum:
    def __init__(self, theta1, theta2):
        """
        This class handles the animating of both the pendulum and double pendulum

        -----------------

        theta1: np.array
                All the theta values that the first pendulum passes through
        theta2: np.array
                All the theta values that the second pendulum (if it exists) passes through
        """
        self.theta1 = theta1
        self.theta2 = theta2

    def single_pendulum_animation(self):
        """
        Animates the single pendululm
        """
        x1_pos = np.sin(self.theta1)
        y1_pos = -np.cos(self.theta1)


        fig, ax = plt.subplots()

        
        ax.set_xlim(-3, 3)
        ax.set_ylim(-3, 1)
        
        animated_line, = ax.plot([0], [0], linewidth = 5, c = "black")
        animated_plot, = ax.plot([x1_pos[0]], [y1_pos[0]], "o", markersize = 30)
        

        def animate(frame):
            animated_line.set_data([0, x1_pos[frame]], [0, y1_pos[frame]])
            animated_plot.set_data([x1_pos[frame]], [y1_pos[frame]])

            return animated_plot

        animated = animation.FuncAnimation(fig = fig, func = animate, frames = 200, interval = 50)
        ax.set_aspect('equal')
        
        plt.show()
        writer = animation.PillowWriter(fps=15, metadata=dict(artist='Me'),bitrate=1800)
        animated.save('single_pendulum.gif', writer=writer)
        writer.finish()
        
        

    def double_pendulum_animation(self):
        """
        Animates the double pendulum
        """
        x1_pos = 3*np.sin(self.theta1)
        y1_pos = -3*np.cos(self.theta1)

        x2_pos = 3*np.sin(self.theta1) + 3*np.sin(self.theta2)
        y2_pos = -3*np.cos(self.theta1) - 3*np.cos(self.theta2)
        fig, ax = plt.subplots()

        
        ax.set_xlim(-4, 4)
        ax.set_ylim(-8, 2)


        
        animated_line, = ax.plot([0], [0], linewidth = 5, c = "black")
        animated_line2, = ax.plot([x1_pos[0]], [y1_pos[0]], linewidth = 5, c = "black")

        animated_plot, = ax.plot([x1_pos[0]], [y1_pos[0]], "o", markersize = 30)
        animated_plot2, = ax.plot([x2_pos[0]], [y2_pos[0]], "o", markersize = 30, c="red")
        

        def animate(frame):
            animated_line.set_data([0, x1_pos[frame]], [0, y1_pos[frame]])
            animated_plot.set_data([x1_pos[frame]], [y1_pos[frame]])

            animated_line2.set_data([x1_pos[frame], x2_pos[frame]], [y1_pos[frame], y2_pos[frame]])
            animated_plot2.set_data([x2_pos[frame]], [y2_pos[frame]])

            return animated_plot

        animated = animation.FuncAnimation(fig = fig, func = animate, frames = 500, interval = 0.0000000000001)
        
        
        ax.set_aspect('equal')
        plt.show()

        writer = animation.PillowWriter(fps=30, metadata=dict(artist='Me'),bitrate=1800)
        animated.save('double_pendulum.gif', writer=writer)
        writer.finish()

if __name__ == "__main__":
    
    #some example code

    def x(t, x, x_prime, y, y_prime, y_double_prime): #example first pendulum equation for double pendulum
        return -9.8*np.sin(x) - 2 * (x - y)
    
    def y(t, y, y_prime, x, x_prime, x_double_prime): #example second pendulum equation for double pendulum
        return -9.8*np.sin(y) - 2 * (y - x)


    def test(t, x, x_prime): #example single pendulum equation
        return -np.sin(x)
    
    

    leap = LeapFrogCoupled.LeapFrogCoupled(x, np.pi/2, 0, 0, y, 0, 0, 0, 30, 0.01)
    inte = leap.integrate_equation()

    leap2 = LeapFrog.LeapFrog(test, 0.1, 0, 500)
    inte2 = leap2.integrate_equation()

    Pendulum(inte2[0], 0).single_pendulum_animation() #animates the single pendulum
    Pendulum(inte[0], inte[1]).double_pendulum_animation() #animates the double pendulum
    