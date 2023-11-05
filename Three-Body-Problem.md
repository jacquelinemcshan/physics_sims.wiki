# The Physics

## Setup
Consider three point masses, where the only force acting on these three masses is the gravitational force, and we are not going to take into account collisions (that is a project for a later date). Our goal is to describe the equations of motion for each mass. 

<p align="center">
<img align="middle" src="https://github.com/jacquelinemcshan/physics_sims/blob/main/3%20Body%20Gravity/3_body_diagram.png"
 alt="Diagram of Triple Pendulum" width="350"/></center>
</p>

## The Coordinate System and Velocity Components
Since we are going to end up with nine equations of motion, we are going to stick to generalized formulas in Cartesian coordinates. Let the distance between two arbitrary masses, $m_i$ and $m_j$, be described by 
```math
\begin{equation}
r_{ij}= \sqrt{x_{ij}^2+y_{ij}^2+z_{ij}^2} \text{,}
\end{equation}
```
where $`x_{ij}=x_i-x_j`$, $y_{ij}=y_i-y_j$, and $z_{ij}=z_i-z_j$.

Since the position of each mass is a function of time, that means that the velocity components are simply take the form $`\dot{q}_{ij}=\dot{q}_i-\dot{q}_j`$ for $`\dot{x}_{ij}`$, $`\dot{y}_{ij}`$, and $`\dot{z}_{ij}`$.

##  The Lagrangian
Now, let us set up the Lagrangian. The potential energy of this system is the gravitational energy given by 
```math 
\begin{equation}
U= -\sum_{i}\sum_{j}\frac{Gm_i m_j}{r_{ij}}
\end{equation}
```
such that $i \neq j$. 

The kinetic energy is 
```math
T= \frac{1}{2}\sum_i m_i \dot{r}_i^2 \text{.}
```

Thus, the Lagrangian is 
```math 
\begin{equation}
\begin{split}
L&=T-U\\
&=\frac{1}{2}\sum_i m_i \dot{r}_i^2+\sum_{i}\sum_{j}\frac{Gm_i m_j}{r_{ij}} \text{.}
\end{split}
\end{equation}
```
## The Equations of Motion
To get the equations of motion, we are going to use the second form of the Euler Equation:
```math 
\begin{equation}
\frac{\partial}{\partial q_i}L-\frac{d}{dt}\frac{\partial}{\partial \dot{q}_i}L=0 \text{.}
\end{equation}
```

We will walk through how to find equations of motion for the x components of the motion of the masses. It boils down to applying the chain rule a few times. We will fix one $i$ and such that 
```math 
L=\frac{1}{2}m_i \dot{r}_i^2+\sum_{j}\frac{Gm_i m_j}{r_{ij}} \text{.}

```

We see that
```math
\begin{split}
\frac{\partial}{\partial x_i}L &= \frac{\partial}{\partial x_i}
\left(\frac{1}{2}m_i \dot{r}^2_i+\sum_{j}\frac{Gm_i m_j}{r_{ij}}\right)\\
& = \frac{\partial}{\partial x_i}\sum_{j}\frac{Gm_i m_j}{r_{ij}}\\
&=Gm_i\sum_j m_j\frac{x_i-x_j}{r^3_{ij}}\\
&=Gm_i\sum_j \frac{m_j x_{ij}}{r^3_{ij}} \text{.}
\end{split}
```
We also need to take the partial derivative of L with respect to $`\dot{x}_i`$
```math
\begin{split}
\frac{\partial}{\partial \dot{x}_i}L &=\frac{\partial}{\partial \dot{x}_i}
\left(\frac{1}{2} m_i \dot{r}^2_i+\sum_{j}\frac{Gm_i m_j}{r_{ij}}\right)\\
&=\frac{\partial}{\partial \dot{x}_i} \frac{1}{2}m_i {\dot{x}^2}_i= \frac{m_1}{2} 2 \dot{x}_i\\
&= m_i \dot{x}_i \text{,}
\end{split}
```
Then we take the time derivative of our result above which gives

```math
\frac{d}{dt}\frac{\partial}{\partial \dot{x}_i}L = \frac{d}{dt} m_i \dot{x}_i= m_i \ddot{x}_i \text{.}
```

Throwing our results into the second form of the Euler Equation, we get

```math
\begin{split}
Gm_i\sum_j \frac{m_j x_{ij}}{r^3_{ij}} - m_i \ddot{x}_i &=0 \\
G\sum_j \frac{m_j x_{ij}}{r^3_{ij}} - \ddot{x}_i &=0 \quad \text{where } i \neq k \text{.}
\end{split}
```

Following the same procedure for y and z-components, we get 

```math
G\sum_j \frac{m_j y_{ij}}{r^3_{ij}} - \ddot{y}_i =0 \quad and \quad G\sum_j \frac{m_j z_{ij}}{r^3_{ij}} - \ddot{z}_i =0 \text{,}
```
where $` i \neq k`$. 

## ODE Setup

# The Code

Here is the link to the full code of this [simulation](https://github.com/jacquelinemcshan/physics_sims/blob/main/3%20Body%20Gravity/3_body_grav_problem.py).
### Libraries
```
import numpy as np
from numpy.linalg import inv
from scipy.integrate import solve_ivp
```

### ODE
```
def 3_body_ODE(t, y):
             xa, rhoxa,ya, rhoya, za, rhoza, xb, rhoxb,yb, rhoyb, zb, rhozb, xc, rhoxc, yc, rhoyc, zc, rhozc =y
             
             rab=np.sqrt((xa-xb)**2+(ya-yb)**2+(za-zb)**2)
             rac= np.sqrt((xa-xc)**2+(ya-yc)**2+(za-zc)**2)
            
             rba=np.sqrt((xb-xa)**2+(yb-ya)**2+(zb-za)**2)
             rbc=np.sqrt((xb-xc)**2+(yb-yc)**2+(zb-zc)**2)
             
             rca=np.sqrt((xc-xa)**2+(yc-ya)**2+(zc-za)**2)
             rcb=np.sqrt((xc-xb)**2+(yc-yb)**2+(zc-zb)**2) 
             
             Mat=np.identity(9)
             invMat=inv(Mat)  
             
             f1, f2 = [-G*((mb*(xa-xb)/rab**3)+(mc*(xa-xc)/rac**3))],[-G*((mb*(ya-yb)/rab**3)+(mc*(ya-yc)/rac**3))]
             f3 = [-G*((mb*(za-zb)/rab**3)+(mc*(za-zc)/rac**3))]
             
             f4, f5 = [-G*((ma*(xb-xa)/rba**3)+(mc*(xb-xc)/rbc**3))],[-G*((mb*(yb-ya)/rba**3)+(mc*(yb-yc)/rbc**3))]
             f6 = [-G*((mb*(zb-za)/rba**3)+(mc*(zb-zc)/rbc**3))]
             
             f7, f8 = [-G*((ma*(xc-xa)/rca**3)+(mb*(xc-xb)/rcb**3))],[-G*((ma*(yc-ya)/rca**3)+(mb*(yc-yb)/rcb**3))]
             f9 = [-G*((ma*(zc-za)/rca**3)+(mb*(zc-zb)/rcb**3))]
             
             f=np.array([f1,f2,f3,f4,f5,f6,f7,f8,f9]) 
             
             invMatf=invMat.dot(f)
             
             dxa,dya,dza=rhoxa,rhoya,rhoza
             drhoxa,drhoya,drhoza=invMatf[0], invMatf[1], invMatf[2] 
             
             dxb,dyb,dzb=rhoxb,rhoyb,rhozb 
             drhoxb,drhoyb,drhozb=invMatf[3], invMatf[4], invMatf[5] 
             
             dxc,dyc,dzc=rhoxc,rhoyc,rhozc 
             drhoxc,drhoyc,drhozc=invMatf[6], invMatf[7], invMatf[8]
             
             return (dxa, drhoxa, dya, drhoya, dza, drhoza,  dxb, drhoxb, dyb, drhoyb, dzb, drhozb, 
            dxc, drhoxc, dyc, drhoyc, dzc, drhozc)
```

### Solver
```
 def grav_body_solver(*args):
            y0=[xa_ini,v_xa_ini, ya_ini,v_ya_ini, za_ini, v_za_ini,xb_ini,v_xb_ini, yb_ini,v_yb_ini, zb_ini, v_zb_ini,
                xc_ini,v_xc_ini, yc_ini,v_yc_ini, zc_ini, v_zc_ini]
            tmax=5*10**5/2
            dt=0.1
            t = np.arange(0, tmax, dt)
            
            func=solve_ivp(3_body_ODE, [0,tmax], y0, method='DOP853', dense_output=False, t_eval=t)
            return(func)
```
