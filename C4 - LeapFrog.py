import numpy as np
import matplotlib.pyplot as plt


class LeapFrog:
    def __init__(self, x_double_prime, x_0, x_prime_0, t, step_size = 0.1):
        """
        Object to store data
        
        Parameters
        ----------------------
        x_double_prime: function
                        Should be the second order differential in terms of x , x prime and t
                        eg:
                            def second_order(t, x, x_prime):
                                return x + t - x_prime
        x_0: float
            Initial value of x
        
        x_prime_0: float
                    Initial value of x prime
        
        step_size: float
                    The delta time t
        
        t: float
            Time value to integrate to 
        """
        self.x_double_prime = x_double_prime
        self.x_0 = x_0
        self.x_prime_0 = x_prime_0
        self.t = t
        
        self.step_size = step_size
        
        self.n = int(t/step_size)
        
        self.t_0 = np.arange(0, self.t, self.step_size)
        
        self.x_array = np.zeros(self.n)
        self.x_prime_array = np.zeros(self.n)
        self.x_double_prime_array = np.zeros(self.n)
        
        self.x_array[0] = x_0
        self.x_prime_array[0] = x_prime_0
        self.x_double_prime_array[0] = self._x_double_prime_n(self.x_double_prime, 0, self.x_0, self.x_prime_0)

    def _x_double_prime_n(self, func, t, x, x_prime):
        return func(t, x, x_prime)
    
    def _x_prime_next_half_n(self, x_prime, x_double_prime):
        return x_prime + x_double_prime * (self.step_size/2)
    
    def _x_next_n(self, x, x_prime_half):
        return x + x_prime_half*self.step_size
    
    def _x_prime_next_n(self, x_prime_half, x_double_prime):
        return x_prime_half + x_double_prime * (self.step_size/2)
    
    def _zeroth_order_values(self):
        return self.x_array
    
    def _first_order_values(self):
        return self.x_prime_array
    
    
    
    def integrate_equation(self):
        for i in range(1, self.n):
            """
            Returns an array containing the estimated [x, x_prime] arrays
            """
            #Applying the leapfrog integration formulas
            x_prime_n_plus_half = self._x_prime_next_half_n(self.x_prime_array[i-1], self.x_double_prime_array[i-1])
            x_n_plus_1 = self._x_next_n(self.x_array[i-1], x_prime_n_plus_half)

            

            x_double_prime_next = self._x_double_prime_n(self.x_double_prime, self.t_0[i-1], x_n_plus_1, self.x_prime_array[i-1])
            
            x_prime_n_plus_one = self._x_prime_next_n(x_prime_n_plus_half, x_double_prime_next)
            

            self.x_array[i] =  x_n_plus_1
            self.x_prime_array[i] = x_prime_n_plus_one
            self.x_double_prime_array[i] = x_double_prime_next

        return [self._zeroth_order_values(), self._first_order_values()]
    

    def plot_against_time(self):
        """
        Plots the data for x and x prime against time
        """
        x, y = self.integrate_equation()
        z = np.linspace(0, self.t, len(self.x_array))

        plt.plot(z, x, label = r"$\theta$")
        plt.plot(z, y, label = r"$\dot{\theta}$")
        plt.legend(prop = {"size": 16})

        plt.xlabel("Time/s")
        plt.show()


if __name__ == "__main__":

    def test(t, x, x_prime): #example damped single pendulum equation
        return -10*np.sin(x) - 0.1 * x_prime
    
    LeapFrog(test, 0.1, 0, 10).plot_against_time()