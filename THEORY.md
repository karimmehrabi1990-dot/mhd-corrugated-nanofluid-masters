# Governing Equations & Body-Fitted Coordinate Transformation

## 1. Dimensionless MHD Natural Convection Formulation

For steady, incompressible, laminar 2D buoyancy-driven convection of an $\mathrm{Al}_2\mathrm{O}_3$–water nanofluid in a closed isosceles triangular cavity subject to a uniform horizontal magnetic field $B_0 \hat{\mathbf{e}}_x$, the dimensionless streamfunction–vorticity–energy equations read:
$$\nabla^2 \psi = -\omega$$
$$u \frac{\partial \omega}{\partial x} + v \frac{\partial \omega}{\partial y} = \mathrm{Pr}\,\frac{\nu_{nf}}{\nu_f} \nabla^2 \omega + \mathrm{Ra}\,\mathrm{Pr}\,\frac{(\rho \beta)_{nf}}{\rho_{nf}\beta_f}\frac{\partial \theta}{\partial x} - \mathrm{Ha}^2\,\mathrm{Pr}\,\frac{\sigma_{nf}/\sigma_f}{\rho_{nf}/\rho_f}\frac{\partial^2 \psi}{\partial x^2}$$
$$u \frac{\partial \theta}{\partial x} + v \frac{\partial \theta}{\partial y} = \frac{\alpha_{nf}}{\alpha_f}\nabla^2 \theta$$
where $u = \partial \psi / \partial y$, $v = -\partial \psi / \partial x$, $\mathrm{Ra}$ is the Rayleigh number, $\mathrm{Pr}$ is the Prandtl number, and $\mathrm{Ha} = B_0 L \sqrt{\sigma_f / \mu_f}$ is the Hartmann number.

## 2. Thermophysical Closure Models

* **Classical Maxwell–Brinkman:** Temperature-independent viscosity $\mu_{nf} = \mu_f / (1 - \phi)^{2.5}$ and static Maxwell thermal conductivity ratio.
* **Khanafer–Vafai Experimental Correlation:** Incorporates explicit temperature dependence $T$ and nanoparticle diameter $d_p$ to capture Brownian micro-convection and interfacial nanolayer effects in $\mathrm{Al}_2\mathrm{O}_3$–water suspensions.

## 3. Corrugated Isosceles Triangle Algebraic Mapping

The bottom wall ($y_b(x) = A \sin(2\pi \lambda x)$ on $x \in [0, 1]$) is heated ($\theta = 1$), while the symmetrically inclined walls ($y_t(x) = H (1 - 2|x - 0.5|)$) are maintained cold ($\theta = 0$). Using the algebraic transformation:
$$\xi = x, \qquad \eta = \frac{y - y_b(x)}{y_t(x) - y_b(x)}$$
the irregular corrugated domain maps to $(\xi, \eta) \in [0, 1]^2$ with Jacobian $J = y_t(x) - y_b(x)$ (regularized smoothly at the apex corners), enabling crisp resolution of thermal boundary layers along wavy peaks and troughs.
