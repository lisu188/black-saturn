# Black Saturn — geodesics of general relativity

The program integrates massive-particle and photon geodesics in the exact stationary, asymptotically flat vacuum solution of Elvang and Figueras (2007). Spacetime has four spatial dimensions and one time dimension. The central horizon has spatial topology $S^3$, and the ring horizon has topology $S^1\times S^2$. The sources rotate in one plane; this is not the doubly spinning 2026 family.

## Coordinates and units

In Weyl–Papapetrou coordinates,

$$ds^2=G_{ab}(\rho,z)dx^a dx^b+f(\rho,z)(d\rho^2+dz^2),\qquad x^a=(t,\psi,\phi).$$

The block order is $(t,\psi,\phi)$. The background is independent of these three coordinates. Default geometry: $L=1$, $(\kappa_1,\kappa_2,\kappa_3)=(0.8,0.5,0.3)$. Rod endpoints are $L^2(0,1,\kappa_1,\kappa_2,\kappa_3)$ in the order $(a_1,a_2,a_3,a_4,a_5)$.

Geometric units use $c=1$. The coordinates $\rho,z$ have units of length squared; $t$ and proper time $\tau$ have units of length. For scale $L_0$, the corresponding physical time unit is $L_0/c$. The angles are in radians.

## Geodesic equations

$$H=\tfrac12\left[f^{-1}(p_\rho^2+p_z^2)+g^{ab}p_a p_b\right],\quad p_a=(-E,L_\psi,L_\phi).$$

Massive particles satisfy $2H=-1$, and photons $2H=0$. The integration parameter is proper time for matter and an affine parameter for photons. The reduced state is $(\rho,z,p_\rho,p_z,t,\psi,\phi)$.

$$\dot\rho=f^{-1}p_\rho,\qquad \dot z=f^{-1}p_z,$$

$$\dot p_i=-\tfrac12\left[\partial_i(f^{-1})(p_\rho^2+p_z^2)+\partial_i g^{ab}p_ap_b\right],\quad i\in\{\rho,z\},$$

$$\dot x^a=g^{ab}p_b.$$

The conserved quantities $E,L_\psi,L_\phi$ are fixed parameters of this Hamiltonian reduction, not separately integrated variables. Frame dragging follows from the off-diagonal metric term. In particular, ZAMO angular velocity is $\omega_{\rm ZAMO}=-g_{t\psi}/g_{\psi\psi}$, so $L_\psi=0$ does not imply $\dot\psi=0$.

## Initial conditions and numerical method

Local velocities are defined in the orthonormal zero-angular-momentum observer (ZAMO) frame, in order $(v_{\hat\rho},v_{\hat z},v_{\hat\psi},v_{\hat\phi})$. Matter has $|v|<1$ and Lorentz factor $\gamma=(1-v^2)^{-1/2}$. Photon directions are normalized to unit speed with a positive specified local energy. A photon has no elapsed proper time.

The solver uses adaptive Dormand–Prince 5(4), automatic differentiation of the metric, relative tolerance 2e-12, absolute tolerance 2e-14 and default maximum step 0.035. Diagnostics include absolute and normalized mass-shell residual $|2H+\kappa|$ ($\kappa=1$ for matter, 0 for light), local speed, future direction, and step counts. The constant Killing momenta alone are not evidence of integration accuracy.

## Orbits and boundaries

Default ring horizon: $\rho=0$, $z\in[0.3,0.5]$; central horizon: $\rho=0$, $z\in[0.8,1]$. Remaining rods describe axes. The default positive cutoff is $\rho=0.001$. Stopping at this cutoff is an approach to a horizon or a coordinate axis, not integration through the horizon. An axis is not capture. Exiting the finite outer domain does not establish escape.

Ergoregion: $g_{tt}>0$; crossing $g_{tt}=0$ is allowed. Algebraically regular metric formulas avoid division by the vanishing $H_y$ at this surface.

The default stable toroidal geodesic is at $\rho=0.36,z=0.60$ with local velocities $(0,0,0.3667051179204249,0.7472190644323995)$. Its Killing constants are approximately $E=1.045338567646255$, $L_\psi=1.218009877390270$, $L_\phi=0.790436412490491$. The fixed-momentum reduced-potential Hessian eigenvalues are about 5.7444 and 8.2794. The nearby ±1% velocity perturbations remain bounded over the reference test. A reference toroidal geodesic at $\rho=1,z=0.6$ has a negative Hessian eigenvalue of approximately -0.2265 and is unstable to small perturbations. Energy above one alone does not establish escape.

Local test-particle orbit stability is not stability of the spacetime against perturbations. The program does not integrate Einstein's equations in time, include backreaction or simulate mergers.

The auxiliary spatial projection is not an isometric embedding. Apparent intersections are not necessarily physical intersections, and shared affine/proper animation time does not imply simultaneous coordinate time.

## Reference

H. Elvang, P. Figueras, [Black Saturn](https://arxiv.org/abs/hep-th/0701035), JHEP 05 (2007) 050.
