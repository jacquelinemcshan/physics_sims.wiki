# The Physics

## Setting up the Problem

Consider a pendulum with three point masses ($`m_1`$, $`m_2`$, and $`m_3`$) where the strings holding the masses are massless. Our goal is to describe the equations of motion for each mass.

<p align="center">
<img align="middle" src="https://github.com/jacquelinemcshan/physics_sims/blob/main/Triple%20Pendulum/pendulum_diagram.png"
 alt="Diagram of Triple Pendulum" width="350"/></center>
</p>

## The Coordinate System, Velocity Components, and Equations of Energy

Since we have three masses, we are going find the position coordinates, velocity components, and equations of energy and just list them out for each mass. Remember $`T`$ represents kinetic energy and $`U`$ represents potential energy. For the sake of space, I am not going to go through the derivations of each coordinate and velocity component. 

### Mass 1 ($`m_1`$)

```math
\begin{matrix}
x_1= l_1 \sin \theta_1 & y_1=l_1(1-\cos \theta_1)  \\
\dot{x}_1 = l_1 \cos \theta_1 \dot{\theta}_1 & \dot{y}_1 =l_1 \sin \theta_1 \dot{\theta}_1 \\
\end{matrix}
```

```math
\begin{matrix}
T_1=\frac{1}{2} m_1 l_1^2 \dot{\theta}_1\\
U_1=m_1 g l_1 (1- \cos \theta_1 )
\end{matrix}
```

### Mass 2 ($`m_2`$)
```math
\begin{matrix}
x_2= l_1 \sin \theta_1 + l_2 \sin \theta_2 & y_2=l_1(1-\cos \theta_1)+l_2(1-\cos \theta_2) \\
\dot{x}_2 = l_1 \cos \theta_1 \dot{\theta}_1 + l_2 \cos \theta_2 \dot{\theta}_2 & \dot{y}_2 =l_1 \sin \theta_1 \dot{\theta}_1 + l_2 \sin \theta_2 \dot{\theta}_2 \\
\end{matrix}
```

```math
\begin{matrix}
 T_2=\frac{1}{2} m_2( l_1^2 \dot{\theta}_1 + l_2^2 \dot{\theta}_2 +2 l_1 l_2 \dot{\theta}_1 \dot{\theta}_2 \cos (\theta_1 - \theta_2)) \\
U_2=m_2 g (l_1- l_1 \cos \theta_1 + l_2 - l_2 \cos \theta_2 )
\end{matrix}
```

### Mass 3 ($`m_3`$)
```math
\begin{matrix}
x_3= l_1 \sin \theta_1 + l_2 \sin \theta_2 + l_3 \sin \theta_3 & y_3=l_1(1-\cos \theta_1)+l_2(1-\cos \theta_2) +l_3(1-\cos \theta_3)\\
\dot{x}_2 = l_1 \cos \theta_1 \dot{\theta}_1 + l_2 \cos \theta_2 \dot{\theta}_2 + l_3 \cos \theta_3 \dot{\theta}_3 & \dot{y}_1 =l_1 \sin \theta_1 \dot{\theta}_1 + l_2 \sin \theta_2 \dot{\theta}_2 + l_3 \sin \theta_3 \dot{\theta}_3 \\
\end{matrix}
\\
```
```math
\begin{matrix}
T_3=\frac{1}{2} m_2( l_1^2 \dot{\theta}_1 + l_2^2 \dot{\theta}_2 + l_3^2 \dot{\theta}_3 + 2 l_1 l_2 \dot{\theta}_1 \dot{\theta}_2 \cos (\theta_1 - \theta_2) + 2 l_1 l_3 \dot{\theta}_1 \dot{\theta}_3 \cos (\theta_1 - \theta_3)+ 2 l_2 l_3 \dot{\theta}_2 \dot{\theta}_3 \cos (\theta_2 - \theta_3))\\
U_3=m_2 g (l_1- l_1 \cos \theta_1 + l_2 - l_2 \cos \theta_2 )\\
\end{matrix}
```
## The Lagrangian

Let $`M_1 = m_1 +m_2 + m_3`$, $`M_2 = m_1 + m_2`$, and $`l=l_1+l_2+l_3`$

```math
L= \frac{M_1 L_1^2 \dot{\theta}_1^2}{2} + M_2 \left ( \frac{L_2^2 \dot{\theta}_2^2}{2} + L_1 L_2 \dot{\theta}_1 \dot{\theta}_2 \cos (\theta_1 - \theta_2 ) \right ) + \frac{m_3 L_3^2 \dot{\theta}_3^2}{2} + m_3 L_1 L_3 \dot{\theta}_1 \dot{\theta}_3 \cos (\theta_1 - \theta_3) + m_3 L_2 L_3 \dot{\theta}_2 \dot{\theta}_3 \cos (\theta_2 - \theta_3 ) - M_1 g L_1 (1-\cos \theta_1) - M_2 g L_2 (1-\cos \theta_2) -  m_3 g L_3 (1-\cos  \theta_3)
```

## The Equations of Motion

### Mass 1 ($`m_1`$)
```math

\frac{\partial L_1}{\partial \theta_1} = -M_1 L_1 L_2 \dot{\theta}_1 \dot{\theta}_2 \sin (\theta_1 - \theta_2) - m_3 L_1 L_3 \dot{\theta}_1 \dot{\theta}_3 \sin (\theta_1 - \theta_3) - M_1 g L_1 \sin \theta_1

```
```math

\frac{\partial L_1}{ \partial \dot{\theta}_1} = M_1 L_1^2 \dot{\theta}_1 + M_2 L_1 L_2 \dot{\theta}_2 \cos(\theta_1 - \theta_2) + m_3 L_1 L_3 \dot{\theta}_3 \cos (\theta_1 - \theta_3)  -M_1 L_1 L_2 \dot{\theta}_2 \sin (\theta_1 - \theta_2)(\dot{\theta}_1-\dot{\theta}_2)- m_3 L_1 L_3 \dot{\theta}_3 \sin (\theta_1 - \theta_3) (\dot{\theta}_1-\dot{\theta}_3)

```

```math

\frac{d}{dt}\frac{\partial L_1}{\partial \dot{\theta}_1} = M_1 L_1^2 \ddot{\theta}_1 + M_2 L_1 L_2 \ddot{\theta}_2 \cos(\theta_1 - \theta_2) + m_3 L_1 L_3 \ddot{\theta}_3 \cos (\theta_1 - \theta_3)


```

```math

\frac{\partial L_1}{ \partial \theta_1} - \frac{d}{dt}\frac{\partial L_1}{\partial \dot{\theta}_1} =

```

### Mass 2 ($`m_2`$)

```math
\frac{\partial L_2}{\partial \theta_2} =

\frac{\partial L_2}{ \partial \dot{\theta}_2} =

\frac{d}{dt}\frac{\partial L_2}{\partial \dot{\theta}_2} =

\frac{\partial L_2}{ \partial \theta_2} - \frac{d}{dt}\frac{\partial L_2}{\partial \dot{\theta}_2} =

```

### Mass 3 ($`m_3`$)
```math
\frac{\partial L_3}{\partial \theta_3} =

\frac{\partial L_3}{ \partial \dot{\theta}_3} =

\frac{d}{dt}\frac{\partial L_3}{\partial \dot{\theta}_3} =

\frac{\partial L_3}{ \partial \theta_3} - \frac{d}{dt}\frac{\partial L_3}{\partial \dot{\theta}_3} =

```

# The Code
Here is the link to the full code of this [simulation](https://github.com/jacquelinemcshan/physics_sims/blob/main/Triple%20Pendulum/tripendulum.py).
## Libraries

```
import numpy as np
from numpy.linalg import inv
from scipy.integrate import solve_ivp
```

## ODE

```
def der_eq(t, y):
            theta1, omega1, theta2, omega2, theta3, omega3=y

            c1, c2, c3 = np.cos(theta1-theta2), np.cos(theta2-theta3), np.cos(theta1-theta3)
            s1, s2, s3 = np.sin(theta1-theta2), np.sin(theta2-theta3), np.sin(theta1-theta3)
       
            Mat=np.array([[M1*L1, M2*L2*c1, m3*L3*c3], [M2*L1*c1, M2*L2, m3*L3*c2], [m3*L1*c3, m3*L2*c2, m3*L3]])
            invMat=inv(Mat)
        
            f=np.array([[-M1*g*np.sin(theta2)-M2*L2*(omega2**2)*s1-m3*L3*(omega3**2)*s3],
               [-M2*g*np.sin(theta2)+M2*L1*(omega1**2)*s1-m3*L3*(omega3**2)*s2],
               [m3*g*np.sin(theta3)+m3*L1*(omega1**2)*s3-m3*L3*(omega3**2)*s2]])
        
            invMatf=invMat.dot(f)
        
            dtheta1=omega1
            domega1=invMatf[0]
            dtheta2=omega2
            domega2=invMatf[1]
            dtheta3=omega3
            domega3=invMatf[2]
        
            return dtheta1, domega1, dtheta2, domega2,  dtheta3, domega3
```
## Solver

```
def pendulum_solver(*args):
            tmax= 10.5
            dt=0.005
            t = np.arange(0, tmax, dt)
            y0=[ini1, 0,ini2, 0, ini3, 0]
        
            func=solve_ivp(der_eq, [0,tmax], y0, method='Radau', t_eval=t)
            return func
```





