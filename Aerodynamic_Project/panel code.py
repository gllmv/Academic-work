# -*- coding: utf-8 -*-
"""
Created on Mon Dec 16 18:31:56 2024

@author: Sharath
"""

import numpy as np
import matplotlib.pyplot as plt

def main():

    # Define airfoil and other parameters
    NACA = (0, 0, 18)  # Example NACA profile
    c = 1.0  # Chord length (e.g., 1 meter)
    V_inf = 50.0  # Free-stream velocity in m/s
    N = 100  # Number of panels
    autoplot = False  # Disable plotting within the panel method
    
    # Define range of angles of attack (in degrees) and convert to radians
    alpha_degrees = np.linspace(-10, 15, 50)  # From -10 to 15 degrees
    alpha_radians = np.deg2rad(alpha_degrees)
    
    # Compute lift coefficient (Cl) for each angle of attack
    cl_values = []
    
    for alpha in alpha_radians:
        cl, cd, _, _, _ = panel_method(NACA, c, V_inf, alpha, N, autoplot)
        cl_values.append(cl)
    
    # Plot Cl vs alpha
    plt.figure()
    plt.plot(alpha_degrees, cl_values, label="Panel Method", linewidth=2)
    plt.axhline(0, color='k', linestyle='--', linewidth=0.5)
    plt.axvline(0, color='k', linestyle='--', linewidth=0.5)
    plt.xlabel("Angle of Attack (degrees)")
    plt.ylabel("Lift Coefficient (Cl)")
    plt.title("Cl vs Angle of Attack")
    plt.grid(True, linestyle='--', alpha=0.6)
    plt.legend()
    plt.show()


def panel_method(NACA, c, V_inf, alpha_radians, N, autoplot):
    """
    Perform the panel method for airfoil analysis.

    Parameters:
        NACA (tuple): NACA profile parameters (e.g., (2, 4, 12) for NACA 2412).
        c (float): Chord length.
        V_inf (float): Free-stream velocity.
        alpha (float): Angle of attack in radians.
        N (int): Number of panels.
        autoplot (bool): If True, plots the results.

    Returns:
        cl, cd, h_cp, x_m, V_t: Lift coefficient, drag coefficient, control point figure, x-coordinates of control points, tangential velocities.
    """

    # Extract info from NACA parameters
    e = NACA[0] / 100
    p = NACA[1] / 10
    t = NACA[2] / 100

    # Define the thickness function, theta angle, and camber line
    T = lambda x: 10 * t * c * (0.2969 * np.sqrt(x/c) - 0.126 * (x/c) -
                                0.3537 * (x/c)**2 + 0.2843 * (x/c)**3 - 0.1015 * (x/c)**4)

    if p != 0:
        theta = lambda x: np.arctan(-2 * e * (x - c * p) / (c * p**2) * ((x/c <= p)) +
                                     -2 * e * (x - c * p) / (c * (p - 1)**2) * ((x/c > p)))
        Y_m = lambda x: (e * x / p**2 * (2*p - x/c) * (x/c <= p) +
                         e * (c - x) / ((1 - p)**2) * (1 + x/c - 2*p) * (x/c > p))
    else:
        theta = lambda x: np.arctan(-2 * e * (x - c * p) / (c * (p - 1)**2) * ((x/c > p)))
        Y_m = lambda x: e * (c - x) / ((1 - p)**2) * (1 + x/c - 2*p) * (x/c > p)

    # Define surface functions
    X_u = lambda x: x + 0.5 * T(x) * np.sin(theta(x))
    X_l = lambda x: x - 0.5 * T(x) * np.sin(theta(x))
    Y_u = lambda x: Y_m(x) + 0.5 * T(x) * np.cos(theta(x))
    Y_l = lambda x: Y_m(x) - 0.5 * T(x) * np.cos(theta(x))

    # Generate x-coordinates for plotting the profile
    x_fine = np.linspace(0, c, 1000)
    XX_u = X_u(x_fine)
    XX_l = X_l(x_fine)
    YY_u = Y_u(x_fine)
    YY_l = Y_l(x_fine)

    if autoplot:
        plt.figure()
        plt.plot(XX_u, YY_u, label='Upper Surface')
        plt.plot(XX_l, YY_l, label='Lower Surface')
        plt.axis('equal')
        plt.legend()
        plt.title("Airfoil Shape")

    # Generate panel points
    xi = np.linspace(0, 2 * np.pi, N + 1)
    x_var = c * 0.5 * (np.cos(xi) + 1)

    x = np.concatenate([X_l(x_var[:N//2]), X_u(x_var[N//2:])])
    y = np.concatenate([Y_l(x_var[:N//2]), Y_u(x_var[N//2:])])

    # Initialize arrays
    x_m = np.zeros(N)
    y_m = np.zeros(N)
    cos_theta = np.zeros(N)
    sin_theta = np.zeros(N)
    theta_p = np.zeros(N)
    l = np.zeros(N)
    n = np.zeros((2, N))
    t = np.zeros((2, N))

    # Compute panel properties
    for i in range(N):
        l[i] = np.linalg.norm([x[i+1] - x[i], y[i+1] - y[i]])
        x_m[i] = (x[i] + x[i+1]) / 2
        y_m[i] = (y[i] + y[i+1]) / 2
        cos_theta[i] = (x[i+1] - x[i]) / l[i]
        sin_theta[i] = (y[i+1] - y[i]) / l[i]
        theta_p[i] = np.arctan2(sin_theta[i], cos_theta[i])
        n[:, i] = [-sin_theta[i], cos_theta[i]]
        t[:, i] = [cos_theta[i], sin_theta[i]]

    if autoplot:
        plt.figure()
        plt.plot(x, y, '-o', label='Panels')
        plt.quiver(x_m, y_m, 0.2 * l * n[0, :], 0.2 * l * n[1, :], label='Normals')
        plt.quiver(x_m, y_m, 0.2 * l * t[0, :], 0.2 * l * t[1, :], label='Tangents')
        plt.legend()

    # Compute matrices
    A = np.zeros((N, N))
    B = np.zeros((N, N))
    C = np.zeros((N, N))
    D = np.zeros((N, N))
    E = np.zeros((N, N))
    F = np.zeros((N, N))
    G = np.zeros((N, N))

    for i in range(N):
        for j in range(N):
            A[i, j] = -(x_m[i] - x[j]) * cos_theta[j] - (y_m[i] - y[j]) * sin_theta[j]
            B[i, j] = (x_m[i] - x[j])**2 + (y_m[i] - y[j])**2
            C[i, j] = np.sin(theta_p[i] - theta_p[j])
            D[i, j] = np.cos(theta_p[i] - theta_p[j])
            E[i, j] = (x_m[i] - x[j]) * sin_theta[j] - (y_m[i] - y[j]) * cos_theta[j]
            F[i, j] = np.log(1 + (l[j]**2 + 2 * A[i, j] * l[j]) / B[i, j])
            G[i, j] = np.arctan2(E[i, j] * l[j], A[i, j] * l[j] + B[i, j])

    # Construct right-hand side vector b
    b = np.concatenate([V_inf * np.sin(theta_p - alpha_radians), [V_inf * (np.cos(theta_p[0] - alpha_radians) + np.cos(theta_p[-1] - alpha_radians))]])

    # Create M matrix
    M1 = np.zeros((N, N))
    M2 = np.zeros(N)
    M3 = np.zeros(N)
    M4 = -2 * np.pi

    for j in range(N):
        for i in range(N):
            if i != j:
                M1[i, j] = (C[i, j] * F[i, j]) / 2 - D[i, j] * G[i, j]
                M2[i] += (D[i, j] * F[i, j]) / 2 + C[i, j] * G[i, j]
            else:
                M1[i, j] = np.pi

        if j != N - 1 and j != 0:
            M3[j] = (D[N-1, j] * F[N-1, j]) / 2 + C[N-1, j] * G[N-1, j] + \
                    (D[0, j] * F[0, j]) / 2 + C[0, j] * G[0, j]
            M4 -= ((C[N-1, j] * F[N-1, j]) / 2 - D[N-1, j] * G[N-1, j] + \
                   (C[0, j] * F[0, j]) / 2 - D[0, j] * G[0, j])

    M = 1 / (2 * np.pi) * np.block([
        [M1, M2.reshape(-1, 1)],
        [M3, M4]
    ])

    # Solve for unknowns
    unk = np.linalg.solve(M, b)
    q = unk[:N]
    gamma = unk[-1]

    # Compute lift coefficient
    cl = 2 * gamma / (V_inf * c) * np.sum(l)

    # Compute tangential velocities and pressure coefficient
    V_t = np.zeros(N)
    cp = np.zeros(N)

    for i in range(N):
        V_t[i] = V_inf * np.cos(theta_p[i] - alpha_radians)
        for j in range(N):
            if j != i:
                V_t[i] -= q[j] / (2 * np.pi) * ((D[i, j] * F[i, j]) / 2 + C[i, j] * G[i, j])
            else:
                V_t[i] += gamma / (2 * np.pi) * np.pi

        cp[i] = 1 - (V_t[i] / V_inf)**2

    # Compute drag coefficient
    cx = 1 / c * np.sum(cp * l * cos_theta)
    cy = 1 / c * np.sum(cp * l * sin_theta)
    cd = -cy * np.cos(alpha_radians) + cx * np.sin(alpha_radians)

    # Ensure x and cp have the same dimensions for upper and lower surfaces
    x_upper = x[:N//2] if len(x[:N//2]) == len(cp[:N//2]) else x[:len(cp[:N//2])]
    x_lower = x[N//2:] if len(x[N//2:]) == len(cp[N//2:]) else x[-len(cp[N//2:]):]
    
    # Plot Cp distribution
    plt.figure()
    plt.plot(x_upper, cp[:len(x_upper)], label="Upper Surface")
    plt.plot(x_lower, cp[len(x_upper):], label="Lower Surface")
    plt.xlabel("x/c")
    plt.ylabel("Cp")
    plt.title("Pressure Coefficient Distribution")
    plt.legend()
    plt.grid(True)
    plt.show()

    return cl, cd, cp, x_m, V_t







# Execute the script
if __name__ == "__main__":
    main()