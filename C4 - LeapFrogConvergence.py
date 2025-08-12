import LeapFrog
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

#Note that code takes a minute or two to run due to the incredibly small time steps involved
g = 9.8
l = 3.0

def simple_pendulum(t, x, x_prime):
    return -(g/l) * np.sin(x)

time_step = np.array([0.0000001, 0.000001, 0.00001, 0.0001, 0.001, 0.01, 0.05, 0.06, 0.07, 0.08, 0.09, 0.1, 0.5, 1])
log_time = np.log10(time_step)
log_error = np.zeros(14)

for i in range(14):
    #Generates points for estimate solution and real solution
    estimate_solution = LeapFrog.LeapFrog(simple_pendulum, 0.1, 0, 2*np.pi, time_step[i]).integrate_equation()[0]
    real_solution = 0.1*np.cos(np.sqrt(g/l)*np.arange(0, 2*np.pi, time_step[i])[:-1])

    #Calculates average error
    difference = abs(estimate_solution - real_solution)
    average_error = np.mean(difference)

    #Logs the average error and adds to lists
    
    log_error[i] = np.log10(average_error)


plt.scatter(log_time, log_error)
plt.xlabel(r"$log_{10}(\Delta t)$")
plt.ylabel(r"$log_{10}(Error)$")
plt.title("Log Graph of Error Against Time Step")
plt.show()


#Here we will look more closely at the time step range 0.05 to 1 

time_step = np.array([0.05, 0.06, 0.07, 0.08, 0.09, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9])
log_time = np.log10(time_step)
log_error = np.zeros(14)

for i in range(14):
    #Generates points for estimate solution and real solution
    estimate_solution = LeapFrog.LeapFrog(simple_pendulum, 0.1, 0, 2*np.pi, time_step[i]).integrate_equation()[0]
    real_solution = 0.1*np.cos(np.sqrt(g/l)*np.arange(0, 2*np.pi, time_step[i])[:-1])

    #Calculates average error
    difference = abs(estimate_solution - real_solution)
    average_error = np.mean(difference)

    #Logs the average error and adds to lists
    
    log_error[i] = np.log10(average_error)


def proportionality_constant(x, a):
    return a*(x**2)

def quadratic(x, a, b, c):
    return a*(x**2) + b*x + c

estimate = curve_fit(proportionality_constant, 10**log_time, 10**log_error)
estimates = curve_fit(quadratic, 10**log_time, 10**log_error)


print(estimate) #Estimated proportionality constant with covariance matrix
print(estimates) #Estimated quadratic fit

x = np.linspace(0, 1, 100)
y = estimate[0][0]*(x**2)

plt.scatter(10**log_time, 10**log_error)
plt.plot(x, y, label = "Estimated fit")

plt.xlabel(r"$\Delta t$")
plt.ylabel(r"$Error$")

plt.legend()
plt.title("Error Against Time Step")
plt.show()