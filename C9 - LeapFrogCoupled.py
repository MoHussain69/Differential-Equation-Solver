import numpy as np
import matplotlib.pyplot as plt


class LeapFrogCoupled:
    def __init__(self, x_double_prime, x_0, x_prime_0, x_double_prime_0 , y_double_prime, y_0, y_prime_0, y_double_prime_0, t, step_size = 0.1):
        """
        Object to store data 

        This class is designed to handle integration of coubled differential equations
        
        Parameters
        ----------------------
        x_double_prime: function
                        Should be the second order differential in terms of x and t
                        eg:
                            def second_order(t, x, x_prime, y, y_prime, y_double_prime):
                                return -(2/3)*(y_double_prime*np.cos(x-y) + (y_prime**2)*np.sin(x-y)) - 0.1*np.sin(x) - 0.1*x_prime
        x_0: float
            Initial value of x
        
        x_prime_0: float
                    Initial value of x prime
        
        x_double_prime_0: float
                        Initial value of x double prime

        y_double_prime: function
                        Should be the second order differential in terms of x and t
                        eg:
                            def second_order(t, x, x_prime, y, y_prime, y_double_prime):
                                return -(x_double_prime*np.cos(x-y) - (x_prime**2)*np.sin(x-y)) - 0.1*np.sin(y) - 0.1*y_prime
        y_0: float    
            Initial value of y
        
        y_prime_0: float
                    Initial value of y prime
        
        y_double_prime_0: float
                        Initial value of y double prime
        
        step_size: float
                    The delta time t
        
        t: float
            Time value to integrate to 
        """
        self.x_double_prime = x_double_prime
        self.x_0 = x_0
        self.x_prime_0 = x_prime_0
        self.x_double_prime_0 = x_double_prime_0

        self.y_double_prime = y_double_prime
        self.y_0 = y_0
        self.y_prime_0 = y_prime_0
        self.y_double_prime_0 = y_double_prime_0

        self.t = t
        
        self.step_size = step_size
        
        self.n = int(t/step_size)
        
        self.t_0 = np.arange(0, self.t, self.step_size)
        self.x_array = np.zeros(self.n)
        self.x_prime_array = np.zeros(self.n)
        self.x_double_prime_array = np.zeros(self.n)
        
        self.x_array[0] = x_0
        self.x_prime_array[0] = x_prime_0
        self.x_double_prime_array[0] = x_double_prime_0
        

        self.y_array = np.zeros(self.n)
        self.y_prime_array = np.zeros(self.n)
        self.y_double_prime_array = np.zeros(self.n)
        
        self.y_array[0] = y_0
        self.y_prime_array[0] = y_prime_0
        self.y_double_prime_array[0] = y_double_prime_0
        
        
    def _x_double_prime_n(self, func, t, x, x_prime, y, y_prime, y_double_prime):
        return func(t, x, x_prime, y, y_prime, y_double_prime)
    
    def _x_prime_next_half_n(self, x_prime, x_double_prime):
        return x_prime + x_double_prime * (self.step_size/2)
    
    def _x_next_n(self, x, x_prime_half):
        return x + x_prime_half*self.step_size
    
    def _x_prime_next_n(self, x_prime_half, x_double_prime):
        return x_prime_half + x_double_prime * (self.step_size/2)
    
    
    def _y_double_prime_n(self, func, t, y, y_prime, x, x_prime, x_double_prime):
        return func(t, y, y_prime, x, x_prime, x_double_prime)
    
    def _y_prime_next_half_n(self, y_prime, y_double_prime):
        return y_prime + y_double_prime * (self.step_size/2)
    
    def _y_next_n(self, y, y_prime_half):
        return y + y_prime_half*self.step_size
    
    def _y_prime_next_n(self, y_prime_half, y_double_prime):
        return y_prime_half + y_double_prime * (self.step_size/2)
    
    def _x_values(self):
        return self.x_array
    
    def _y_values(self):
        return self.y_array
    
    def _x_prime_values(self):
        return self.x_prime_array
    
    def _y_prime_values(self):
        return self.y_prime_array
    
    def integrate_equation(self):

        """
        Returns an array containing the estimated [x, y, x_prime, y_prime] arrays
        """
        for i in range(1, self.n):
            
            #Applying the leapfrog integration formulas
            x_prime_n_plus_half = self._x_prime_next_half_n(self.x_prime_array[i-1], self.x_double_prime_array[i-1])
            x_n_plus_1 = self._x_next_n(self.x_array[i-1], x_prime_n_plus_half)


            x_double_prime_next = self._x_double_prime_n(self.x_double_prime, self.t_0[i], x_n_plus_1, self.x_prime_array[i-1], self.y_array[i-1], self.y_prime_array[i-1], self.y_double_prime_array[i-1])
             
            x_prime_n_plus_one = self._x_prime_next_n(x_prime_n_plus_half, x_double_prime_next)
           
            
            y_prime_n_plus_half = self._y_prime_next_half_n(self.y_prime_array[i-1], self.y_double_prime_array[i-1])
            y_n_plus_1 = self._y_next_n(self.y_array[i-1], y_prime_n_plus_half)


            y_double_prime_next = self._y_double_prime_n(self.y_double_prime, self.t_0[i], y_n_plus_1, self.y_prime_array[i-1], self.x_array[i-1], self.x_prime_array[i-1], self.x_double_prime_array[i-1])
             
            y_prime_n_plus_one = self._y_prime_next_n(y_prime_n_plus_half, y_double_prime_next)

            self.x_array[i] = x_n_plus_1
            self.x_prime_array[i] = x_prime_n_plus_one
            self.x_double_prime_array[i] = x_double_prime_next

            self.y_array[i] = y_n_plus_1
            self.y_prime_array[i] = y_prime_n_plus_one
            self.y_double_prime_array[i] = y_double_prime_next

        return [self._x_values(), self._y_values(), self._x_prime_values(), self._y_prime_values()]

    def plot_against_time(self):
        x, y, x_prime, y_prime = self.integrate_equation()
        z = np.linspace(0, self.t, len(self.x_array))
        
        fig, ax = plt.subplots(2,2)
        ax[0,0].plot(z, x, label = r"$\theta_1$")
        ax[0,0].plot(z, y, label = r"$\theta_2$")
        ax[0,0].title.set_text(r"Evolution of $\theta_1$ and $\theta_2$")
        

        ax[0,1].plot(z, x_prime, label = r"$\dot{\theta_1}$")
        ax[0,1].plot(z, y_prime, label = r"$\dot{\theta_2}$")
        ax[0,1].title.set_text(r"Evolution of $\dot{\theta_1}$ and $\dot{\theta_2}$")


        ax[1,0].plot(x, x_prime)
        ax[1,0].title.set_text(r"Evolution of $\theta_1$ and $\dot{\theta_1}$")
        ax[1,0].set_xlabel(r"$\theta_1$")
        ax[1,0].set_ylabel(r"$\dot{\theta_1}$")

        ax[1,1].plot(y, y_prime)
        ax[1,1].title.set_text(r"Evolution of $\theta_2$ and $\dot{\theta_2}$")
        ax[1,1].set_xlabel(r"$\theta_2$")
        ax[1,1].set_ylabel(r"$\dot{\theta_2}$")


        plt.legend(prop = {"size": 16})



        ax[0,0].set_xlabel("Time/s")
        ax[0,1].set_xlabel("Time/s")

        plt.show()

if __name__ == "__main__":

    #some example code

    def x(t, x, x_prime, y, y_prime, y_double_prime): #example first pendulum equation for double pendulum
        return -9.8*np.sin(x) - 2 * (x - y)
    
    def y(t, y, y_prime, x, x_prime, x_double_prime): #example second pendulum equation for double pendulum
        return -9.8*np.sin(y) - 2 * (y - x)
    
    LeapFrogCoupled(x, np.pi/2, 0, 0, y, 0, 0, 0, 30, 0.01).plot_against_time()