# Exact Black Saturn metric

Source: Elvang and Figueras, [Black Saturn](https://arxiv.org/abs/hep-th/0701035), equations 2.19–2.35 and 3.1–3.19. The implemented family is singly spinning, stationary and asymptotically flat.

## Parameters and regularity

$$0<\kappa_3<\kappa_2<\kappa_1<1,\quad L>0,\quad (a_1,a_2,a_3,a_4,a_5)=L^2(0,1,\kappa_1,\kappa_2,\kappa_3).$$

For the $\epsilon=+1$ balanced branch,

$$\bar c_2=\frac{1}{\kappa_2}\left[\frac{\kappa_1-\kappa_2}{\sqrt{\kappa_1(1-\kappa_2)(1-\kappa_3)(\kappa_1-\kappa_3)}}-1\right],$$

$$c_1=L\sqrt{\frac{2\kappa_1\kappa_2}{\kappa_3}},\quad c_2=c_1(1-\kappa_2)\bar c_2,\quad q=\frac{c_1\bar c_2}{1+\kappa_2\bar c_2},\quad k=|1+\kappa_2\bar c_2|^{-1}.$$

Reversing $c_1,c_2,q$ reverses rotation. The default parameters yield $c_1\approx1.632993161855452$, $c_2\approx-0.323685820439498$, $q\approx-0.807414294027620$, $k\approx1.247219128924647$.

## Metric functions

$$R_i=\sqrt{\rho^2+(z-a_i)^2},\quad \mu_i=R_i-(z-a_i),\quad B_{ij}=\rho^2+\mu_i\mu_j.$$

For $z\ge a_i$, use $\mu_i=\rho^2/[R_i+(z-a_i)]$ to avoid cancellation.

$$\mu_i-\mu_j=\frac{(a_i-a_j)(\mu_i+\mu_j)}{R_i+R_j}.$$

$$G_x=\frac{\rho^2\mu_4}{\mu_3\mu_5},\quad G_y=\frac{\mu_3\mu_5}{\mu_4},\quad P=B_{34}^2B_{15}B_{45}.$$

$$M_0=\mu_2\mu_5^2(\mu_1-\mu_3)^2(\mu_2-\mu_4)^2B_{12}^2B_{14}^2B_{23}^2,$$

$$M_1=\mu_1^2\mu_2\mu_3\mu_4\mu_5\rho^2(\mu_1-\mu_2)^2(\mu_2-\mu_4)^2(\mu_1-\mu_5)^2B_{23}^2,$$

$$M_2=\mu_2\mu_3\mu_4\mu_5\rho^2(\mu_1-\mu_2)^2(\mu_1-\mu_3)^2B_{14}^2B_{25}^2,$$

$$M_3=2\mu_1\mu_2\mu_3\mu_4\mu_5(\mu_1-\mu_3)(\mu_1-\mu_5)(\mu_2-\mu_4)B_{11}B_{22}B_{14}B_{23}B_{25},$$

$$M_4=\mu_1^2\mu_2\mu_3^2\mu_4^2(\mu_1-\mu_5)^2B_{12}^2B_{25}^2,$$

$$F=\mu_1\mu_5(\mu_1-\mu_3)^2(\mu_2-\mu_4)^2B_{13}B_{23}B_{14}B_{24}B_{25}B_{35}\prod_{i=1}^{5}B_{ii}.$$

$$H_x=\frac{M_0+c_1^2M_1+c_2^2M_2+c_1c_2M_3+c_1^2c_2^2M_4}{F},$$

$$H_y=\frac{\mu_3}{\mu_4F}\left[M_0\frac{\mu_1}{\mu_2}-c_1^2M_1\frac{\rho^2}{\mu_1\mu_2}-c_2^2M_2\frac{\mu_1\mu_2}{\rho^2}+c_1c_2M_3+c_1^2c_2^2M_4\frac{\mu_2}{\mu_1}\right],$$

$$\omega=\frac{2}{F\sqrt{G_x}}\left[c_1R_1\sqrt{M_0M_1}-c_2R_2\sqrt{M_0M_2}+c_1^2c_2R_2\sqrt{M_1M_4}-c_1c_2^2R_1\sqrt{M_2M_4}\right].$$

$$ds^2=-\frac{H_y}{H_x}\left[dt+\left(\frac{\omega}{H_y}+q\right)d\psi\right]^2+k^2H_xP(d\rho^2+dz^2)+\frac{H_xG_y}{H_y}d\psi^2+G_xd\phi^2.$$

Thus $f=k^2H_xP$, $g_{tt}=-H_y/H_x$, $g_{t\psi}=-(\omega+qH_y)/H_x$, and $g_{\phi\phi}=G_x$. The determinant of the $(t,\psi)$ block is $-G_y$, and $\det G=-\rho^2$.

$$g^{tt}=-g_{\psi\psi}/G_y,\quad g^{t\psi}=g_{t\psi}/G_y,\quad g^{\psi\psi}=-g_{tt}/G_y,\quad g^{\phi\phi}=1/G_x.$$

## Ergoregion regularity

$H_y=0$ is an ergosurface, not a horizon. Avoid the removable singularity in the direct expression for $g_{\psi\psi}$:

$$N=FH_x,\quad \widetilde Q=M_0\frac{\mu_2}{\mu_1}-c_1^2M_1\frac{\mu_1\mu_2}{\rho^2}-c_2^2M_2\frac{\rho^2}{\mu_1\mu_2}+c_1c_2M_3+c_1^2c_2^2M_4\frac{\mu_1}{\mu_2},$$

$$g_{\psi\psi}=\mu_5\frac{\widetilde Q}{N}-\frac{2q\omega+q^2H_y}{H_x}.$$

This follows from $\sqrt{M_0M_4}=Z\sqrt{M_1M_2}$ and $M_3=2(Z+1)\sqrt{M_1M_2}$, with $Z=(\rho^2+\mu_1\mu_2)^2/[\rho^2(\mu_1-\mu_2)^2]$. Long-double arithmetic and automatic differentiation are used; there is no smoothing or Newtonian fallback.

## Horizons and axes

At $\rho=0$:

| z interval | Meaning |
|---|---|
| [a5,a4] | Ring horizon |
| [a3,a2] | Central horizon |
| (-infinity,a5) and (a4,a3) | Regular phi axis |
| (a2,infinity) | Regular psi axis |

The Weyl chart does not cross the horizons. The integration stops at a positive cutoff and distinguishes horizon rods from axes.

$$\Omega_{BH}=\frac{1+\kappa_2\bar c_2}{L}\sqrt{\frac{\kappa_2\kappa_3}{2\kappa_1}}\frac{\kappa_3(1-\kappa_1)-\kappa_1(1-\kappa_2)(1-\kappa_3)\bar c_2}{\kappa_3(1-\kappa_1)+\kappa_1\kappa_2(1-\kappa_2)(1-\kappa_3)\bar c_2^2},$$

$$\Omega_{BR}=\frac{1+\kappa_2\bar c_2}{L}\sqrt{\frac{\kappa_1\kappa_3}{2\kappa_2}}\frac{\kappa_3-\kappa_2(1-\kappa_3)\bar c_2}{\kappa_3-\kappa_3(\kappa_1-\kappa_2)\bar c_2+\kappa_1\kappa_2(1-\kappa_3)\bar c_2^2}.$$

For the auxiliary visualization let $Z=z-a_2$, $u=\sqrt{\sqrt{\rho^2+Z^2}-Z}$, $v=\sqrt{\sqrt{\rho^2+Z^2}+Z}$; project $(u\cos\psi,u\sin\psi,v\cos\phi,v\sin\phi)$. This is an asymptotically Cartesian coordinate representation, not an isometric embedding.

Prior validation compared the polynomial form and inverse-scattering construction using independent high-precision mpmath evaluation. The built-in tests check the determinant, inverse, derivatives, reduced vacuum equations, axis regularity, horizon generators and asymptotic normalization; see TEST-RESULTS.txt.
