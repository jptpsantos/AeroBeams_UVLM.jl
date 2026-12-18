# Wing–propeller coupling with a geometrically nonlinear beam: formulation

This document derives the equations implemented in `nonlinear_wing_propeller` for a
propeller (pylon + spinning rotor) mounted on a geometrically nonlinear AeroBeams
wing, with both lifting systems represented in one UVLM. It states every coupling
term between the wing and the propeller, shows where each comes from, and shows that
the linear Chang model (`chang_linear_aeroelastic`) is recovered as the small-motion
limit. Sections 13 and 14 apply the same formulation to the Pazy wing with a propeller
scaled from Xu's, and to the Xu and Bohnisch cases of `wing_propeller_aeroelastic`.
Source locations are given as `file:function`, relative to this folder.

Contents

1. Notation, frames and rotation parameters
2. The nonlinear wing: AeroBeams mixed beam equations
3. The Chang assumed-mode pylon (reduced support)
4. Kinetic energy of the installed propeller on a moving carrier
5. Equations of motion of the reduced support (moving-base gyrostat)
6. Insertion into the beam equations and carrier kinematics
7. Linear limit: recovery of Chang's matrices, including the gyroscopic blocks
8. Beam-pylon variant: flexible pylon and tip gyrostat
9. Aerodynamic coupling: geometry, mesh velocity and load transfer
10. The assembled coupled problem and its solution
11. Catalogue of wing–propeller coupling terms
12. Assumptions, limits and open points
13. The Pazy wing with a propeller scaled from Xu's
14. Xu and Bohnisch cases: the nonlinear wing against the linear model

---

## 1. Notation, frames and rotation parameters

### 1.1 Frames

| Symbol | Definition | Axes |
|---|---|---|
| $U$ | Inertial aerodynamic frame, also AeroBeams' global basis $A$ (here $A\equiv U$, $v_A=\omega_A=0$) | $x$ chord-aft/downstream, $y$ span (root→tip), $z$ up |
| $b$ | Undeformed wing section frame (AeroBeams basis $b$) | $b_1$ span, $b_2$ chord aft, $b_3$ down |
| $S$ | Chang's linear structural frame; identical to $b$ | span, chord aft, down |

The constant map from section to aerodynamic axes is

$$
R_0 \equiv R_{U\leftarrow b}=R_{U\leftarrow S}=\begin{bmatrix}0&1&0\\1&0&0\\0&0&-1\end{bmatrix},
\qquad R_0=R_0^{T}=R_0^{-1}.
$$

It is a rotation by $\pi$ about $(e_x+e_y)/\sqrt2$, entered as Wiener–Milenković (WM)
parameters $p_0=(2\sqrt2,2\sqrt2,0)$ (`AeroBeamsWing.jl:CHANG_WING_P0`).

### 1.2 Rotations

$[a]_\times$ is the skew matrix with $[a]_\times b=a\times b$ and $\operatorname{vee}([a]_\times)=a$.
The elementary active rotations (`UVLM.RotationMatrix`) are $R_x(\cdot),R_y(\cdot),R_z(\cdot)$,
right-handed.

At a structural node $i$, AeroBeams stores the displacement $u_i$ and WM parameters
$p_i$ (in $U$). The section orientation and the **deformation rotation** are

$$
R_{\mathrm{sec},i}=R_{\mathrm{WM}}(p_i)\,R_0,\qquad D_i\equiv R_{\mathrm{sec},i}R_0^{T}=R_{\mathrm{WM}}(p_i),\qquad D_i(0)=I .
$$

$D_i$ is the rotation that carries anything rigidly attached to the node. The section
chord director is $d_{2,i}=R_{\mathrm{sec},i}e_2$, which equals $e_x$ in the undeformed state.

WM parameters are **not** an angular velocity. Physical angular velocity and
acceleration follow from the rotation tensor itself:

$$
[\omega]_\times=\dot D D^{T},\qquad [\alpha]_\times=\frac{d}{dt}\bigl(\dot D D^{T}\bigr)=\ddot D D^{T}+\dot D\dot D^{T}.
\tag{1.1}
$$

(`AeroBeamsWing.jl:wm_spatial_angular_kinematics` evaluates $\dot D,\ddot D$ by automatic
differentiation of $D(p+t\dot p+\tfrac12t^2\ddot p)$ at $t=0$.)

### 1.3 Propeller coordinates and spin

Each reduced support has relative coordinates $\eta=(\theta,\psi)$: pitch $\theta$ about the
span axis and yaw $\psi$ about the structural *down* axis. In $U$,

$$
R_{\mathrm{rel}}(\eta)=R_y(\theta)\,R_z(-\psi),\qquad R_{\mathrm{spin}}(t)=R_x(-\Omega t).
\tag{1.2}
$$

The shaft points along $-e_x$ (upstream). The rotor spins with prescribed constant $\Omega$,
and its polar spin inertia is $J_s$. Define

$$
h \equiv J_s\Omega,\qquad H_0=-h\,e_x \quad\text{(spin angular momentum at the reference).}
$$

$J_s=I_{x,\mathrm{prop}}=K_{\mathrm{twist}}/\omega_{\mathrm{twist}}^2$ is Chang's calibrated value.

---

## 2. The nonlinear wing: AeroBeams mixed beam equations

### 2.1 Continuous equations

AeroBeams implements the geometrically exact mixed formulation of Hodges. Here $A\equiv U$
is inertial and $(\,)'=\partial/\partial x_1$ is along the undeformed reference line. Write
$\mathcal R = R_{\mathrm{WM}}(p)R_0$. The section force $F$ and moment $M$, strains
$\gamma,\kappa$ and momenta $P,H$ are in the deformed section frame. The equations are

$$
\begin{aligned}
(\mathcal R F)' + f &= \frac{d}{dt}(\mathcal R P),\\
(\mathcal R M)' + \mathcal R\bigl[(a_1+\gamma)\times F\bigr] + m &= \frac{d}{dt}(\mathcal R H) + \mathcal R\,(V\times P),\\
u' &= \mathcal R(a_1+\gamma)-R_0a_1,\\
p' &= H_T^{-1}(p)\,R_0\,\kappa,\\
\mathcal R V &= \dot u,\qquad \mathcal R\Omega = H_T(p)^T\,\dot p .
\end{aligned}
\tag{2.1}
$$

The constitutive and inertia laws are

$$
\begin{bmatrix}\gamma\\\kappa\end{bmatrix}=\mathcal C\begin{bmatrix}F\\M\end{bmatrix},\qquad
\begin{bmatrix}P\\H\end{bmatrix}=\mathcal I\begin{bmatrix}V\\\Omega\end{bmatrix}
=\begin{bmatrix}\mathcal I_{11}&\mathcal I_{12}\\\mathcal I_{21}&\mathcal I_{22}\end{bmatrix}\begin{bmatrix}V\\\Omega\end{bmatrix}.
\tag{2.2}
$$

The discrete element residual is in AeroBeams `Core.jl`:
- `element_static_residual!` holds the $F,M$ derivative and compatibility terms.
- `element_steady_residual!` holds $\mathcal R(V\times P)$ and the kinematic equations.
- `element_transient_residual!` holds $\frac{d}{dt}(\mathcal RP)=\dot{\mathcal R}P+\mathcal R\dot P$ and $\frac{d}{dt}(\mathcal RH)=\dot{\mathcal R}H+\mathcal R\dot H$.

Two points matter for the propeller coupling:

- **Nodal balance in spatial components.** At a special node, AeroBeams writes force and
  moment balance (equation rows `eqs_Fu`, `eqs_Fp`) in $U$ components. An external
  **spatial** wrench $(F^{\mathrm{ext}},M^{\mathrm{ext}})$ enters these rows directly, with
  no $H_T(p)$ conversion. The conversion to WM space is carried by the compatibility rows.
- **Gyrostat form.** The angular-momentum term already has the form
  $\frac{d}{dt}(\mathcal R H)$. Any constant body-fixed angular momentum $h_b$ carried by
  the section would add $\dot{\mathcal R}h_b=\omega\times(\mathcal R h_b)$. This is exactly
  the gyroscopic moment derived for the rotor below (Sections 5 and 8).

### 2.2 Wing data in AeroBeams form

**Inertia** (`AeroBeamsWing.jl:_wing_element_inertias`). Chang supplies conservative nodal
$6\times6$ spatial inertia blocks $B_k$ about the elastic axis: mass, first moments and the
full inertia tensor. The code first forms nodal densities $\mathcal I_k=B_k/\ell_k$, where
$\ell_k$ is the nodal control length. It interpolates them linearly in span, integrates
exactly over each element, and averages:

$$
\bar{\mathcal I}_e=\frac1{L_e}\int_{e}\mathcal I(y)\,dy,\qquad
\sum_eL_e\bar{\mathcal I}_e=\sum_kB_k\quad(\text{checked to }10^{-12}).
\tag{2.3}
$$

**Stiffness** (`_wing_element_stiffness`). Chang's law is in Hermite-slope variables
$(\varepsilon,v'',w'',\phi')$ with $D=\begin{bmatrix}EA&&&\\&EI_z&EI_{zy}&\\&EI_{zy}&EI_y&\\&&&GJ\end{bmatrix}$.
In $b=(\text{span},\text{chord},\text{down})$, the physical curvatures are
$\kappa_2=-w''_{\mathrm{down}}$ and $\kappa_3=v''_{\mathrm{chord}}$. Hence

$$
S_{11}=EA,\; S_{44}=GJ,\; S_{55}=EI_y,\; S_{66}=EI_z,\; S_{56}=S_{65}=-EI_{zy},\;
S_{22}=S_{33}=10^{12}\ \text{(near-rigid shear)}.
\tag{2.4}
$$

The element compliance is the integrated average $\bar{\mathcal C}_e=\frac1{L_e}\int_eS(y)^{-1}dy$.
It is integrated with three-point Gauss quadrature on each sub-interval, split at every
tabulated property break, and then $S_e=\bar{\mathcal C}_e^{-1}$.

**Boundary conditions.** The root node is clamped. Every node, including pylon nodes in
Section 8, carries a named six-component dead-load BC whose values are the spatial
aerodynamic wrench (`set_wing_loads!` → `AeroBeamsCoupling.set_nodal_wrench!`). The wing
model has no native aerodynamics: `surface=nothing`. Gravity is zero.

The discrete wing residual at frozen external loads is written

$$
\mathbf R_{AB}(x;\,\mathbf F_{\mathrm{aero}})=0,
\tag{2.5}
$$

where $x$ is the full AeroBeams mixed unknown vector: element states and special-node
$u,p$ or reactions.

---

## 3. The Chang assumed-mode pylon (reduced support)

The reference installation, in $S$ axes with the pivot on the wing elastic axis, is:
- a pylon of length $L$ and uniform mass per length $\mu_p$, so $m_p=\mu_pL$, running
  upstream from the pivot along $-$chord;
- a rotor of mass $m_r=N_bm_b$ at its tip (the hub);
- total mass $m_P=m_p+m_r$.

Let $s\in[0,L]$ be the distance from the pivot along the pylon.

### 3.1 Rigid carrier motion

A rigid rotation of the installation with the wing node by $\alpha$ about the span axis,
and by $\gamma$ about the down axis, displaces the pylon point at chord position $-s$ by

$$
\delta r = \alpha\,e_1\times(-s\,e_2)+\gamma\,e_3\times(-s\,e_2)=(\gamma s,\;0,\;-\alpha s)\quad\text{in }S.
$$

The first moments and rotational inertias about the pivot are therefore

$$
S_\alpha=S_\gamma=S_{\mathrm{root}}=-\Bigl(m_rL+\frac{m_pL}{2}\Bigr),\qquad
I_\alpha=I_\gamma=I_{\mathrm{root}}=m_rL^2+\frac{m_pL^2}{3}.
\tag{3.1}
$$

In the kinetic energy, $\tfrac12\sum m\,|\dot r_{\mathrm{carrier}}+\delta\dot r|^2$ couples
$\dot w_{\mathrm{down}}$ with $-s\dot\alpha$ and $\dot u_{\mathrm{span}}$ with $+s\dot\gamma$.
This gives the carrier block

$$
A=\begin{bmatrix}
m_P&0&0&0&0&-S_\gamma\\
0&m_P&0&0&0&0\\
0&0&m_P&S_\alpha&0&0\\
0&0&S_\alpha&I_\alpha&0&0\\
0&0&0&0&0&0\\
-S_\gamma&0&0&0&0&I_\gamma
\end{bmatrix}\quad(S\text{ order }[u,v,w,\theta_{\mathrm{span}},\theta_{\mathrm{chord}},\theta_{\mathrm{down}}]).
\tag{3.2}
$$

The pylon lies on the chord axis, so the chord-axis (shaft-roll) rotational inertia is
zero. The block is positive *semi*-definite, as in Chang's data.

### 3.2 Relative (flexible-support) motion: the assumed mode

Chang's coefficients correspond to a cantilever shape whose tip **slope** equals the
relative angle. For pitch,

$$
w_{\mathrm{down}}^{\mathrm{rel}}(s)=-\theta\,\phi(s),\qquad \phi(s)=\frac{s^2}{2L},\qquad \phi(L)=\frac L2,\quad \phi'(L)=1,
\tag{3.3}
$$

and analogously for yaw in the $u_{\mathrm{span}}$ direction. The resulting coefficients are:

$$
\begin{aligned}
S_\theta=S_\psi=S_{\mathrm{modal}}&=-\Bigl(m_r\phi(L)+\mu_p\!\int_0^L\!\phi\,ds\Bigr)=-\Bigl(\frac{m_rL}{2}+\frac{m_pL}{6}\Bigr),\\
I_{\theta\alpha}=I_{\psi\gamma}=I_{\mathrm{cross}}&=m_rL\,\phi(L)+\mu_p\!\int_0^L\! s\,\phi\,ds=\frac{m_rL^2}{2}+\frac{m_pL^2}{8}.
\end{aligned}
\tag{3.4}
$$

These are exactly the values in `reference/chang_model_parameters.jl`, with `d_EA_to_pivot=0`.
The coupling rows are

$$
B=\begin{bmatrix}0&0&S_\theta&I_{\theta\alpha}&0&0\\-S_\psi&0&0&0&0&I_{\psi\gamma}\end{bmatrix}.
\tag{3.5}
$$

The modal inertias are **calibrated**, not integrated:
$I_{n\theta}=K_\theta/\omega_\theta^2$ and $I_{n\psi}=K_\psi/\omega_\psi^2$. So
$M_\eta=\operatorname{diag}(I_{n\theta},I_{n\psi})$ and $K_\eta=\operatorname{diag}(K_\theta,K_\psi)$.

**Modal center.** Under (3.3), the hub at $s=L$ translates by $\phi(L)\theta=\tfrac L2\theta$
and rotates by $\phi'(L)\theta=\theta$. This is the same as a rigid rotation by $\theta$
about the point $L/2$ inboard of the hub, the *modal center*:

$$
r_C=r_A+D\,(d_h-d_m),\qquad d_h=-L\,e_x,\qquad d_m=-a L\,e_x,\quad a=\texttt{hub\_load\_arm\_factor}=\tfrac12 .
\tag{3.6}
$$

This is why the physical hub stays one full pylon length from the pivot, while relative
motion rotates about $r_C$. The aerodynamic geometry (Section 9) and the generalized
loads use the same center, which makes them consistent with (3.3)–(3.4).

### 3.3 Reference installed mass in $U$

With $Q=\operatorname{diag}(R_0,R_0,I_2)$, the reference mass for carrier quasi-velocities
in $U$ plus $\dot\eta$ is

$$
M_0 = Q\begin{bmatrix}A&B^{T}\\B&M_\eta\end{bmatrix}Q^{T}\in\mathbb R^{8\times8}
\qquad(\texttt{ReducedRotor} \text{ constructor}).
\tag{3.7}
$$

### 3.4 The half arm: where the rotor is and why $a=\tfrac12$

**The rotor and its mesh are at $L$, not at $L/2$.** The hub position used for the blade
grids (Section 9.2), the mesh velocity and the rotor inertia is

$$
r_h=r_C+D\,R_{\mathrm{rel}}(\eta)\,d_m
   =r_A+D\,d_h+D\,\bigl(R_{\mathrm{rel}}(\eta)-I\bigr)d_m .
\tag{3.8}
$$

At $\eta=0$ this is $r_A+D\,d_h$, one full pylon length $L$ upstream of the
elastic-axis pivot. The factor $a$ enters only through the *change* caused by the
relative rotation. To first order,

$$
r_h-(r_A+D\,d_h)\approx D\,(\theta\,e_y\times(-aL\,e_x))=D\,(0,0,aL\,\theta)^{T},
\qquad \text{disk tilt}=\theta .
$$

With $a=\tfrac12$ this is exactly the assumed mode (3.3): the hub translates by
$\phi(L)\theta=\tfrac L2\theta$ and the disk tilts by $\phi'(L)\theta=\theta$. The
rigid-wing test in `validation/test_aerodynamic_interface.jl` checks both distances
$|r_h-r_C|=aL$ and $|r_C-r_A|=(1-a)L$, so the hub is $L$ from the pivot.

**Why $a=\tfrac12$.** A uniform cantilever of bending stiffness $EI$ loaded by a tip
moment $M$ deflects as $w(s)=Ms^2/(2EI)$, so

$$
\theta=w'(L)=\frac{ML}{EI},\qquad w(L)=\frac{ML^2}{2EI}=\frac L2\,\theta,\qquad
K_\theta=\frac{M}{\theta}=\frac{EI}{L}.
\tag{3.9}
$$

Chang's shape $\phi=s^2/2L$ is therefore the *exact* static deflection under a pure tip
moment. That is the dominant load on a pylon-mounted rotor: the aerodynamic hub
moments, the 1P moments and the gyroscopic moment $H\times\omega$. The relation
$K=EI/L$ is the same one used to calibrate the beam-pylon variant (Section 8,
$EI=K_\theta L$). Under a tip *force* the exact ratio would be
$w(L)/w'(L)=\tfrac23L$ instead; for a rigid pylon on a torsion spring at the root it
would be $L$ ($a=1$). The value $\tfrac12$ is therefore a modelling choice. It is the one
that makes the geometry consistent with Chang's mass coefficients (3.4), which were
integrated with the same $\phi$.

**Consistency of the generalized loads.** By virtual work with (3.3), a hub wrench
$(F,M)$ contributes $Q_\theta=M_y+\tfrac L2F_z$ (in the pitch sense). This equals the
moment of $(F,M)$ about the modal center $r_C$ projected on the pitch axis,
$a_\theta\cdot M_C$, which is what (9.6) uses. Mass, kinematics and load transfer all use
the same $\phi$; changing $a$ alone would break this.

**Linear code.** `chang_linear_aeroelastic` uses the same geometry: physical hub at
$-L\,e_x$ and load center at $-0.5L\,e_x$. The beam-pylon support (Section 8) makes no
assumed-mode assumption, since the hub is the end node of a flexible beam, and so serves
as an independent check of $a$.

### 3.5 Rigid pylon on a spring hinge (Bohnisch mount, `support = :rigid_pylon`)

The pylon, motor and rotor form one rigid body. It is hinged at a pivot $P$ on the chord
line, at $e=$ `pivot_from_ea_m` from the elastic axis, with pitch and yaw springs
$K_\theta$, $K_\psi$. This is the mount of `wing_propeller_aeroelastic/cases/bohnisch_case.jl`.
The relative coordinates are now *rigid* rotations about $P$:

$$
\delta r=\theta\,e_1\times r_P+\psi\,e_3\times r_P\quad(S\text{ axes}),\qquad
r_C=r_P,\qquad d_m=r_h-r_P .
\tag{3.10}
$$

In the language of (3.6) the arm is $a=1$, measured from the pivot. The hub keeps its
distance from $P$.

With the body data about the pivot, mass $m$, first moment $S_P=\sum m\,x_P$ and
transverse inertia $I_P$, the blocks replacing (3.2)–(3.5) are:

$$
\begin{aligned}
&M_\eta=\operatorname{diag}(I_P,I_P),\qquad S_\theta=S_\psi=S_P,\qquad
I_{\theta\alpha}=I_{\psi\gamma}=I_P+e\,S_P,\\
&S_\alpha=S_\gamma=S_P+e\,m,\qquad I_\alpha=I_\gamma=I_P+2e\,S_P+e^2m .
\end{aligned}
\tag{3.11}
$$

The pitch-plane entries are exactly those of `bohnisch_case.jl`: `pitch_first_moment`,
`pitch_cross_inertia`, `wing_pitch_first_moment` and `wing_pitch_inertia`. Bohnisch's
wing has no in-plane bending, so his yaw rows are zero. The AeroBeams wing bends in
plane, so the same rigid-body values are used for yaw (axisymmetric nacelle), as Chang
does for the reduced support. `dev/chang_nonlinear/validation/check_gyroscopic_whirl.jl` compares (3.11)
with a point-mass integration of the kinetic energy.

The gyroscopic terms are unchanged: they depend only on the spin momentum
$H=-h\,R_{\mathrm{rel}}(\eta)e_x$, which is exact for a rigid body (Section 5).

The defaults in `cases/chang_case.jl` are $e=0$, Chang's pylon and rotor masses (so
$S_P=S_{\mathrm{root}}$ and $I_P=I_{\mathrm{root}}$), and springs
$K=I_P(2\pi f)^2$. These keep Chang's uncoupled 7.97 Hz mount frequency with the rigid
inertia. The carrier block (3.2) is then identical to the reduced support's; only the
relative blocks and the arm change.

The implementation is `src/RigidPylon.jl`. It builds a `ReducedRotor` with these blocks
and a reference geometry with `physical_hub_center_A` $=e+d_m$ and
`load_center_A` $=d_m$.

---

## 4. Kinetic energy of the installed propeller on a moving carrier

### 4.1 Carrier quasi-velocities

The carrier is the wing attachment node $A$. Its position is $r_A$, its spatial velocity
and angular velocity are $v=\dot u_A$ and $\omega$ from (1.1), and its deformation rotation
is $D=D_A$. The body-frame quasi-velocity vector is

$$
\mathbf u=\begin{bmatrix}v_b\\\omega_b\\\dot\eta\end{bmatrix}=\begin{bmatrix}D^Tv\\D^T\omega\\\dot\eta\end{bmatrix}\in\mathbb R^8 .
\tag{4.1}
$$

Expressing the velocities in the carrier frame makes the kinetic energy invariant to
finite rigid carrier rotations (objectivity). This holds even though the support itself
is a small-relative-deformation model.

### 4.2 Ordinary kinetic energy with a moving center of mass

From $M_0$ one reads:
- the reference center of mass $c_0$: $M_{0,v\omega}=-m_P[c_0]_\times$;
- the relative CM modes $C_\eta=M_{0,v\eta}/m_P$, so the CM moves as $c(\eta)=c_0+C_\eta\eta$.

The translational energy of the CM is then

$$
T_{\mathrm{CM}}=\tfrac12 m_P\bigl|v_b+\omega_b\times c(\eta)+C_\eta\dot\eta\bigr|^2=\tfrac12\,\mathbf u^{T}m_P\,L(\eta)^{T}L(\eta)\,\mathbf u,
\qquad L(\eta)=\begin{bmatrix}I_3&-[c(\eta)]_\times&C_\eta\end{bmatrix}.
$$

The implementation keeps all of $M_0$ at $\eta=0$ and replaces only its CM-translational
part by the $\eta$-dependent one. The intrinsic (about-CM, modal) inertia stays frozen:

$$
T_0=\tfrac12\mathbf u^{T}M(\eta)\mathbf u,\qquad M(\eta)=M_0+m_P\bigl(L^TL-L_0^TL_0\bigr),
\tag{4.2}
$$

$$
\frac{\partial M}{\partial\eta_i}=m_P\bigl(L_i^TL+L^TL_i\bigr),\qquad L_i=\begin{bmatrix}0&-[C_\eta e_i]_\times&0\end{bmatrix}
\qquad(\texttt{rotor\_mass\_data}).
\tag{4.3}
$$

### 4.3 Spin kinetic energy: the gyrostat term

The rotor is axisymmetric and spins about its shaft at a constant prescribed relative
rate. Its kinetic energy contains a term **linear** in the support angular velocity. Write
the angular velocity of the pylon/shaft body in carrier axes as

$$
\omega_P=\omega_b+\mathcal A(\eta)\dot\eta,\qquad
\mathcal A(\eta)=\bigl[\,e_y\;\big|\;-R_y(\theta)e_z\,\bigr],
\tag{4.4}
$$

which follows from $\dot R_{\mathrm{rel}}R_{\mathrm{rel}}^T=\dot\theta[e_y]_\times-\dot\psi[R_y(\theta)e_z]_\times$
for (1.2). The spin momentum in carrier axes is

$$
H(\eta)=R_{\mathrm{rel}}(\eta)H_0=-h\,R_y(\theta)R_z(-\psi)e_x=
\begin{bmatrix}-h\cos\theta\cos\psi\\ h\sin\psi\\ h\sin\theta\cos\psi\end{bmatrix}.
\tag{4.5}
$$

The gyrostat kinetic energy, dropping the constant $\tfrac12J_s\Omega^2$, is

$$
T_s=\omega_P\cdot H(\eta)=\omega_b\cdot H(\eta)+\dot\eta^{T}\mathcal A(\eta)^TH(\eta).
\tag{4.6}
$$

The second term is a one-form in the relative coordinates. With $R_y^TH=-hR_z(-\psi)e_x=(-h\cos\psi,\,h\sin\psi,\,0)$,

$$
\mathcal A^TH=\begin{bmatrix}e_y\cdot H\\-e_z\cdot R_y^TH\end{bmatrix}=\begin{bmatrix}h\sin\psi\\0\end{bmatrix}.
\tag{4.7}
$$

The total kinetic energy is $T=T_0+T_s$. Potential and dissipation act on the relative
coordinates only: $V=\tfrac12\eta^TK_\eta\eta$ and $\mathcal D=\tfrac12\dot\eta^TD_\eta\dot\eta$.
Here $D_\eta$ is the symmetric part of Chang's $C_P$, so the antisymmetric spin part is
not counted twice.

---

## 5. Equations of motion of the reduced support (moving-base gyrostat)

### 5.1 Boltzmann–Hamel (Euler–Poincaré) form

The carrier moves on $SE(3)$ and the relative coordinates on $\mathbb R^2$. For
$\mathcal L=T-V$ written in body quasi-velocities, the equations are

$$
\begin{aligned}
\frac{d}{dt}\frac{\partial T}{\partial v_b}+\omega_b\times\frac{\partial T}{\partial v_b}&=f_b,\\
\frac{d}{dt}\frac{\partial T}{\partial \omega_b}+\omega_b\times\frac{\partial T}{\partial \omega_b}+v_b\times\frac{\partial T}{\partial v_b}&=m_b,\\
\frac{d}{dt}\frac{\partial T}{\partial \dot\eta}-\frac{\partial T}{\partial \eta}+K_\eta\eta+D_\eta\dot\eta&=Q_\eta .
\end{aligned}
\tag{5.1}
$$

Here $f_b,m_b$ are the body-axis force and moment the wing exerts on the propeller
installation at the pivot, and $Q_\eta$ are the generalized aerodynamic and pulse loads.

### 5.2 Ordinary part

Let $\boldsymbol\mu=M\mathbf u=(P,\Pi,\mu_\eta)$. Then $\dot{\boldsymbol\mu}=M\dot{\mathbf u}+\dot M\mathbf u$
with $\dot M=\sum_iM_{,\eta_i}\dot\eta_i$. The body-frame acceleration must include the
transport term:

$$
\dot{\mathbf u}=\begin{bmatrix}D^Ta-\omega_b\times v_b\\D^T\alpha\\\ddot\eta\end{bmatrix},
\tag{5.2}
$$

because $\frac{d}{dt}(D^Tv)=D^T\dot v-D^T[\omega]_\times v=D^Ta-\omega_b\times v_b$, and
$\frac{d}{dt}(D^T\omega)=D^T\alpha$. Substituting $T_0$ into (5.1):

$$
f_b^{(0)}=\dot P+\omega_b\times P,\qquad
m_b^{(0)}=\dot\Pi+\omega_b\times\Pi+v_b\times P,\qquad
r_\eta^{(0)}=\dot\mu_\eta-\tfrac12\bigl[\mathbf u^TM_{,\eta_i}\mathbf u\bigr]_{i}+K_\eta\eta+D_\eta\dot\eta .
\tag{5.3}
$$

### 5.3 Gyroscopic part

For $T_s$ from (4.6):

- **Carrier moment.** $\partial T_s/\partial\omega_b=H(\eta)$ and $\partial T_s/\partial v_b=0$. Hence

  $$
  m_b^{(s)}=\frac{d}{dt}H+\omega_b\times H=H_{,\eta}\dot\eta+\omega_b\times H
  =\underbrace{-[H]_\times}_{G_{\omega\omega}}\omega_b+\underbrace{H_{,\eta}}_{G_{\omega\eta}}\dot\eta .
  \tag{5.4}
  $$

- **Relative coordinates.** $\partial T_s/\partial\dot\eta=\mathcal A^TH=(h\sin\psi,0)$ and
  $\partial T_s/\partial\eta=H_{,\eta}^T\omega_b+\partial_\eta(\mathcal A^TH)^T\dot\eta$. Hence

  $$
  r_\eta^{(s)}=\frac{d}{dt}\begin{bmatrix}h\sin\psi\\0\end{bmatrix}-H_{,\eta}^T\omega_b-\begin{bmatrix}0\\h\cos\psi\,\dot\theta\end{bmatrix}
  =\underbrace{-H_{,\eta}^T}_{G_{\eta\omega}}\omega_b+\underbrace{h\cos\psi\begin{bmatrix}0&1\\-1&0\end{bmatrix}}_{G_{\eta\eta}}\dot\eta .
  \tag{5.5}
  $$

  $G_{\eta\eta}$ is the exterior derivative ("curl") of the one-form (4.7).

With translation rows and columns zero, the $8\times8$ gyroscopic operator is

$$
G(\eta)=\begin{bmatrix}0&0&0\\0&-[H]_\times&H_{,\eta}\\0&-H_{,\eta}^T&h\cos\psi\,J_2\end{bmatrix},
\qquad J_2=\begin{bmatrix}0&1\\-1&0\end{bmatrix},\qquad G^T=-G,
\tag{5.6}
$$

$$
H_{,\eta}=\begin{bmatrix}h\sin\theta\cos\psi&h\cos\theta\sin\psi\\0&h\cos\psi\\h\cos\theta\cos\psi&-h\sin\theta\sin\psi\end{bmatrix}
\qquad(\texttt{rotor\_spin\_data}).
$$

Because $G$ is skew, $\mathbf u^TG\mathbf u=0$: gyroscopic coupling transfers energy
between wing and support motions but does no net work. It is a velocity-proportional
term, but it is **not** damping. Physical damping is only $D_\eta$.

### 5.4 Complete component residual

The component returns the required inertial wrench, in $U$, on the left of equilibrium,
plus the relative residual (`rotor_mechanics(::ReducedRotor)`):

$$
W=\begin{bmatrix}D\,(f_b^{(0)})\\D\,(m_b^{(0)}+m_b^{(s)})\end{bmatrix},\qquad
r_\eta=r_\eta^{(0)}+r_\eta^{(s)},\qquad r_\eta-Q_\eta=0 .
\tag{5.7}
$$

---

## 6. Insertion into the beam equations and carrier kinematics

### 6.1 Unified coordinates and where the reaction goes

The propeller installation is not a separate free body. Its carrier coordinates **are**
the wing attachment node's $(u_A,p_A)$. With unknowns $z=(x,\eta)$, the virtual work of
the installation's inertia is $-\delta\mathbf q_A\cdot W-\delta\eta\cdot r_\eta$. Its
contribution therefore enters:

- the attachment node's force/moment balance rows, as $+W$ (the propeller's inertial reaction on the wing is $-W$);
- two new rows for $\eta$, as $r_\eta-Q_\eta$.

The augmented residual (`CoupledSolver.jl:_component_residual`, `_insert_wrench_residual!`) is

$$
\mathcal R(z)=\begin{bmatrix}\mathbf R_{AB}(x;\mathbf F_{\mathrm{aero}})+\sum_j\mathcal P_j\,W_j(x,\eta_j,\dot\eta_j,\ddot\eta_j)\\
r_{\eta,j}(x,\eta_j,\dot\eta_j,\ddot\eta_j)-Q_{\eta,j}\end{bmatrix}=0,
\tag{6.1}
$$

where $\mathcal P_j$ places a $U$ wrench in node $A_j$'s rows, divided by AeroBeams' `forceScaling`.

**No double counting.** The pylon spring $K_\eta\eta$ and damper $D_\eta\dot\eta$ act only
in the $\eta$ rows. Their reaction on the wing is already carried by the coupled
inertial terms, because the generalized coordinates are unified. Adding the support
moment to the wing as an independent load would count it twice. The same holds for
aerodynamics: the hub wrench is split by virtual work into a carrier part and a relative
part (Section 9.3). These are two projections of one load, not two loads.

### 6.2 Carrier kinematics from the beam unknowns

$W$ and $r_\eta$ need $v,\omega,a,\alpha$ at the attachment node. In the current driver
these come from an average-acceleration Newmark reconstruction of the nodal parameter
history $(u,p)$, frozen at $t_n$ (`wing_node_motion`):

$$
\dot q_{n+1}=\frac2{\Delta t}(q_{n+1}-q_n)-\dot q_n,\qquad
\ddot q_{n+1}=\frac2{\Delta t}(\dot q_{n+1}-\dot q_n)-\ddot q_n,\qquad q\in\{u_A,p_A,\eta\},
\tag{6.2}
$$

followed by (1.1) for $\omega,\alpha$ from $(p,\dot p,\ddot p)$.

AeroBeams' own element states $(V,\Omega)$ are integrated by its configured integration
method (trapezoidal by default). Equation (6.2) is a second, compatible but separate
discretization of the same node. Section 12 discusses this.

---

## 7. Linear limit: recovery of Chang's matrices

Linearize about $x$ undeformed ($D=I$), $\eta=0$, at rest, with $\Omega\neq0$. Then
$\mathbf u\approx(\dot u_A,\dot\phi_A,\dot\eta)$, where $\phi_A$ is the small rotation
vector in $U$, $H=H_0=-he_x$, and $M=M_0$.

### 7.1 Mass

Only $M_0\dot{\mathbf u}$ survives at first order. Mapping back with $Q^T$ gives
$\begin{bmatrix}A&B^T\\B&M_\eta\end{bmatrix}$ in $S$. These are exactly Chang's
$G_W$ block (wing–attachment), $F_W=\mathcal T^TB^T$ and $B_P=B\mathcal T$, and
$M_P$ (`assemble_wing_propeller_structure` in the package's `src/aeroelastic/WingPropellerStructure.jl`). The wing's own
inertia corresponds to $M_W$.

### 7.2 Gyroscopic blocks

At $\eta=0$, using (5.6):

$$
G_{\omega\omega}\dot\phi=\dot\phi\times(-he_x)=h\,(0,\,-\dot\phi_z,\,\dot\phi_y),\qquad
G_{\omega\eta}=H_{,\eta}(0)=\begin{bmatrix}0&0\\0&h\\h&0\end{bmatrix},\qquad
G_{\eta\eta}=h\,J_2 .
$$

Convert to $S$ components: $\theta_{\mathrm{span}}=\phi_y$, $\theta_{\mathrm{down}}=-\phi_z$,
and the down-moment row is $-(\text{U-}z\text{ row})$. The left-hand-side gyroscopic terms are:

| Equation (S) | Term | Chang block and entry |
|---|---|---|
| wing $\theta_{\mathrm{span}}$ | $+h\,\dot\theta_{\mathrm{down}}$ | `Cs_W[4,6]` $=+I_x\Omega$ |
| wing $\theta_{\mathrm{down}}$ | $-h\,\dot\theta_{\mathrm{span}}$ | `Cs_W[6,4]` $=-I_x\Omega$ |
| wing $\theta_{\mathrm{span}}$ | $+h\,\dot\psi$ | `H_W[4,ψ]` $=+I_x\Omega$ |
| wing $\theta_{\mathrm{down}}$ | $-h\,\dot\theta$ | `H_W[6,θ]` $=-I_x\Omega$ |
| pylon $\theta$ | $+h\,\dot\theta_{\mathrm{down}}+h\,\dot\psi$ | `D_P[θ,6]`, `Cs_P[θ,ψ]` $=+I_x\Omega$ |
| pylon $\psi$ | $-h\,\dot\theta_{\mathrm{span}}-h\,\dot\theta$ | `D_P[ψ,4]`, `Cs_P[ψ,θ]` $=-I_x\Omega$ |

All four of Chang's skew blocks are therefore one operator acting on the **absolute**
nacelle angular rates, $a=\dot\theta_{\mathrm{span}}+\dot\theta$ and $b=\dot\theta_{\mathrm{down}}+\dot\psi$:

$$
\begin{bmatrix}Q_a\\Q_b\end{bmatrix}_{\mathrm{LHS}}=h\begin{bmatrix}0&1\\-1&0\end{bmatrix}\begin{bmatrix}a\\b\end{bmatrix},
$$

which is the small-angle form of $\omega_P\times H$. Chang's linear model is the
first-order truncation of (5.3)–(5.6). Everything that (5.6) adds beyond it is
geometrically nonlinear:
- $\eta$-dependence of $H$ and of the blocks;
- finite carrier rotation through $D$;
- $v_b\times P$, $\omega_b\times P$, $\omega_b\times\Pi$;
- the moving CM, $\dot M$ and $\partial_\eta T$.

`validation/test_reduced_rotor.jl` checks this reduction numerically, block by block.

### 7.3 Stiffness and damping

$K_\eta$ acts on the relative angles only, so Chang's $K_g$ is block diagonal. There is
no wing–pylon elastic coupling *matrix*. In the nonlinear model, elastic coupling appears
instead through geometry: the pylon spring reaction is carried by the deformed carrier
$D$, and the beam's own geometric stiffness depends on the mean loads, which include
the rotor thrust and moments. Chang's global Rayleigh term $\beta K$ is excluded here.
Its objective nonlinear counterpart would be AeroBeams' sectional stiffness-proportional
damping $\mu_d$.

---

## 8. Beam-pylon variant: flexible pylon and tip gyrostat

### 8.1 Pylon beams

With `solver.support=:beam_pylon`, each pylon is an AeroBeams beam of length $L$. It is
joined to the wing attachment node and points along $-e_x$: section axes
$(b_{p1},b_{p2},b_{p3})=(-e_x,e_y,-e_z)$, $p_0=(0,4,0)$, a $\pi$ rotation about $e_y$. Its
section properties are

$$
S_p=\operatorname{diag}(EA,GA,GA,GJ,EI_{\mathrm{pitch}},EI_{\mathrm{yaw}}),\qquad
\mathcal I_p=\operatorname{diag}(\mu_p,\mu_p,\mu_p,i_r,i_r,i_r).
$$

The defaults are $EI_{\mathrm{pitch}}=K_\theta L$ and $EI_{\mathrm{yaw}}=K_\psi L$. A cantilever
under a pure tip moment $M$ has tip rotation $ML/EI$, so these values reproduce Chang's
static support compliance. They do *not* reproduce the support frequency or effective
inertia. There is no $\eta$ and no assumed mode: the pylon's distributed mass and
elasticity enter the beam equations (2.1) directly, together with all their nonlinear
coupling to the wing through the joint.

### 8.2 Tip gyrostat

The rotor (mass $m$, carried tensor $J$ about the hub, which coincides with its CM)
follows the pylon-tip rotation $D_h=R_{\mathrm{WM}}(p_{\mathrm{tip}})$. Its spin momentum is
$H_U=D_h(-he_x)$. From $T=\tfrac12m|v|^2+\tfrac12\omega^TJ_U\omega+\omega\cdot H_U$, with
$J_U=D_hJD_h^T$, the Euler equations give the required tip wrench:

$$
F=m\,a,\qquad
M=J_U\alpha+\omega\times(J_U\omega)+\underbrace{\omega\times H_U}_{\text{gyroscopic}}
\qquad(\texttt{rotor\_mechanics(::TipRotor)}).
\tag{8.1}
$$

This used $\dot H_U=\omega\times H_U$, since $H_U$ is body-fixed. Equation (8.1) is
inserted at the tip node, as in (6.1). The gyroscopic moment $\omega\times H_U$ is the
point-mass version of the beam term $\dot{\mathcal R}h_b$ from Section 2.1.

At small motion, $\omega\times H_U\approx h\,(0,-\omega_z,\omega_y)$, which is the same
skew operator as in Section 7.2, now acting on the *tip* rotation rate. The beam carries
the gyroscopic moment from the tip to the wing, so the wing–rotor gyroscopic coupling
here is transmitted through the elastic pylon. In the reduced model it appears through
explicit coupling blocks.

Defaults: $m=N_bm_b$ (no stationary nacelle mass is invented), $J_s=I_{x,\mathrm{prop}}$, and
$J=\operatorname{diag}(J_s,J_s/2,J_s/2)$ (thin-disk assumption).

---

## 9. Aerodynamic coupling: geometry, mesh velocity and load transfer

### 9.1 Wing surface from the beam

For aerodynamic station $j$ with linear span weights $w_{ij}$ from the structural nodes,
the chord point at fraction $f$ is built from **rotated** nodal chord offsets. Rotations
are never interpolated:

$$
x_{fj}=\sum_iw_{ij}\Bigl[r_i+\underbrace{(f-f_{EA})\,c_i\,d_{2,i}}_{o_{fi}}\Bigr],\qquad r_i=r_i^0+u_i,\quad d_{2,i}=D_ie_x .
\tag{9.1}
$$

### 9.2 Blade surfaces from the propeller state

For a reference blade point $\rho$ (from `generate_propeller_blades_grid`; radial along
$y$, disk in the $y$–$z$ plane, shaft along $x$), the two variants place it as follows.

Reduced support:

$$
x_b=r_C+D\,R_{\mathrm{rel}}(\eta)\bigl(d_m+R_{\mathrm{spin}}(t)\rho\bigr),\qquad r_C=r_A+D(d_h-d_m),\qquad r_h=r_C+DR_{\mathrm{rel}}d_m .
\tag{9.2}
$$

Beam pylon:

$$
x_b=r_h+D_h\,R_{\mathrm{spin}}(t)\rho .
\tag{9.3}
$$

The rotor azimuth is evaluated from absolute target time, so it is never accumulated.

Equations (9.1)–(9.3) are the **kinematic (geometric) aerodynamic coupling**. Wing
bending and torsion at the attachment translate the hub and tilt the disk through $D$.
Pylon pitch and yaw tilt it further through $R_{\mathrm{rel}}$ or $D_h$. The UVLM sees the
resulting changes in the blades' relative wind, including the cyclic loads behind
whirl-flutter aerodynamic stiffness and damping (the "P-factor" cross-coupling between
pitch and yaw moments).

### 9.3 Mesh velocity

The UVLM no-penetration condition uses the relative surface velocity
$V_{\mathrm{rel}}=-\dot x$. The setting `solver.surface_velocity` selects how $\dot x$
is obtained.

With `:finite_difference` (the default), it is the backward difference
$V_{\mathrm{rel}}=(r^{n}-r^{n+1})/\Delta t$ between the accepted grid and the trial grid.
This is the mean velocity over the step, half a step behind $t_{n+1}$.

With `:analytic`, $\dot x$ at $t_{n+1}$ is the time derivative of (9.1)–(9.3), as in
SHARPy. For the wing, with the nodal velocity $\dot r_i$ and spatial angular velocity
$\omega_i$,

$$
\dot x_{fj}=\sum_iw_{ij}\bigl(\dot r_i+\omega_i\times o_{fi}\bigr).
\tag{9.3a}
$$

For a blade point of the reduced support, with $\omega_A$ the angular velocity of the
attachment node,

$$
\dot x_b=\dot r_A+\omega_A\times(x_b-r_A)+(\dot\theta\,a_\theta+\dot\psi\,a_\psi)\times(x_b-r_C)
+\omega_s\times(x_b-r_h),\qquad \omega_s=-\Omega\,D\,R_{\mathrm{rel}}e_x ,
\tag{9.3b}
$$

with the axes $a_\theta$, $a_\psi$ of (9.5). For the beam pylon,
$\dot x_b=\dot r_h+(\omega_h-\Omega\,D_he_x)\times(x_b-r_h)$. The nodal rates are those
of the trapezoidal rule already used for the attachment node and $\eta$:
$\dot u_{n+1}=2(u_{n+1}-u_n)/\Delta t-\dot u_n$, the same for the rotation parameters,
with $\omega=\mathrm{vee}(\dot RR^{\mathsf T})$. The UVLM evaluates (9.3a)–(9.3b) at its
control points and bound-vortex centers with the same linear weights as the panel
points. The trailing-edge velocity that places the shed wake keeps the backward
difference, so the wake stays attached to the grid.

Either way, for a blade point the velocity contains all of the following:
- spin $\Omega\times$ radius;
- whirl, from $\dot\eta$ or $\omega_h$;
- carrier motion, from wing bending/torsion rates through $\dot D$ and $\dot r_A$.

Aerodynamic damping and the velocity-dependent wing–propeller aerodynamic coupling
therefore emerge from the unsteady UVLM solve. No aerodynamic matrix is assembled.

### 9.4 Load transfer by virtual work

The UVLM returns dimensional vortex-vertex forces $f_k$ paired with their application
points $x_k$. For the wing, the bound vortex rows lie at quarter-panel chord fractions
$f^v_k=\tfrac34f_k+\tfrac14f_{k+1}$, with the trailing edge kept at its physical position.

**Wing.** From (9.1), $\delta x=\sum_iw_{ij}(\delta r_i+\delta\phi_i\times o^v_{fi})$. Equating
$\sum_kf_k\cdot\delta x_k$ with $\sum_i(F_i\cdot\delta r_i+M_i\cdot\delta\phi_i)$ gives

$$
F_i=\sum_kw_{ik}f_k,\qquad M_i=\sum_kw_{ik}\,o^v_{ik}\times f_k
\qquad(\texttt{\_ca\_wing\_loads}).
\tag{9.4}
$$

This is the transpose of the motion map, so it conserves work exactly.

**Rotor, reduced support.** Let $F_h=\sum f_k$ and $M_h=\sum(x_k-r_h)\times f_k$ over all
blades. From (9.2), a blade point moves with the carrier,
$\delta x_b=\delta r_A+\delta\phi_A\times(x_b-r_A)$, and with the relative coordinates,
$\delta x_b=\delta\theta\,a_\theta\times(x_b-r_C)+\delta\psi\,a_\psi\times(x_b-r_C)$, where
the instantaneous relative axes are

$$
a_\theta=D\,e_y,\qquad a_\psi=-D\,R_y(\theta)\,e_z .
\tag{9.5}
$$

The two generalized loads are therefore

$$
\boxed{F_A=F_h,\quad M_A=M_h+(r_h-r_A)\times F_h}\qquad
\boxed{Q_\theta=a_\theta\cdot M_C,\quad Q_\psi=a_\psi\cdot M_C,\quad M_C=M_h+(r_h-r_C)\times F_h}
\tag{9.6}
$$

$(F_A,M_A)$ goes into the attachment node's dead-load BC. $Q_\eta$ goes into the $\eta$
rows of (6.1). Both are required, because each blade point depends on both sets of
coordinates. Their sum is the complete virtual work of the blade loads.

**Rotor, beam pylon.** The hub wrench $(F_h,M_h)$ is applied once, at the pylon-tip node.
The beam carries it to the wing.

**What the wing feels.** With $r_h-r_A=-L\,e_x$ (undeformed) and $U=[\text{downstream},
\text{span},\text{up}]$, the attachment-node moment in (9.6) is

$$
M_A=\bigl(M_{h,x},\;M_{h,y}+L\,F_{h,z},\;M_{h,z}-L\,F_{h,y}\bigr).
$$

So the propeller loads act on every wing deformation:

- **torsion** ($M_{A,y}$): the hub pitching moment plus the normal force times the
  pylon length;
- **out-of-plane bending**: the normal force $F_{h,z}$ and the shaft torque $M_{h,x}$;
- **in-plane bending**: the thrust $F_{h,x}$ and the hub yawing moment, plus the side
  force times $L$;
- **axial**: the side force $F_{h,y}$.

This is the same rule as the linear model (`assemble_structural_aero_load!`).
`validation/check_propeller_wing_loads.jl` found a sign inconsistency in the linear
beam element, which was corrected on 2026-12-09
(`dev/chang_linear/THETA_CHORD_SIGN_FIX.md`). Before that date, the
out-of-plane Hermite row of the element used the slope
$\theta_{\text{chord}}=dw/dy=-\phi_{e_2}$. The nodal mass blocks, the load projection
(`chang_wing_generalized_moment` projects $+M_x$) and the geometry
($\theta_{x,A}=+\theta_{\text{chord}}$) all used the physical rotation $+\phi_{e_2}$. As a
result, the shaft torque $M_{h,x}$ bent the wing the wrong way (14.5% in the static test).
The element now uses $dw/dy=-\theta_{\text{chord}}$. The in-plane row was already
consistent, because $e_3\times e_1=+e_2$ gives $dv/dy=+\theta_{\text{down}}$. The two models
now agree in sign and magnitude for all six hub-wrench components (within 0.5%).
Torsion, in-plane bending and all gyroscopic blocks were never affected, since they use
only $\theta_{\text{span}}$ and $\theta_{\text{down}}$.

### 9.5 Aerodynamic interference

One UVLM system holds the wing and all blades, each with its own free wake. The wing is
interaction group 1, and the blades of rotor $j$ form group $j+1$. With
`interaction_on=true`, mutual induction is included in:
- the influence matrix;
- the wake contribution to the right-hand side;
- the near-field force velocities;
- wake convection.

This is the **aerodynamic interference coupling**: the slipstream and swirl over the
wing, and the wing's upwash at the rotor disk. It changes both the mean loads that set
the nonlinear equilibrium and the unsteady loads that drive stability.

---

## 10. The assembled coupled problem and its solution

### 10.1 Unknowns and equations per time step

For target time $t_{n+1}$:

$$
\mathcal R\bigl(z_{n+1};\,\mathbf F_{\mathrm{aero}}(\mathcal G(z_{n+1}),\Gamma_n,\mathcal W_n),\,Q_\eta(\cdots)\bigr)=0,
\tag{10.1}
$$

where:
- $\mathcal G$ is the geometry map (9.1)–(9.3);
- $\Gamma_n,\mathcal W_n$ are the accepted circulation and wake;
- $\mathbf F_{\mathrm{aero}}$ comes from one UVLM trial, $\mathrm{AIC}\,\Gamma_{n+1}=w(\mathcal G,\dot{\mathcal G},\mathcal W_n)$, followed by the near-field loads and (9.4)/(9.6).

### 10.2 Solution procedure

The solution is partitioned and strong (`solve!(::NonlinearWingPropellerProblem)`).

1. Predict $z^{(0)}$ from nodal and $\eta$ histories, and open one UVLM transaction.
2. **Aerodynamic trial** at $\mathcal G(z^{(k)})$, without advancing the wake. Map the loads.
3. **Structural Newton** at frozen aerodynamic loads:
   $\mathcal J\Delta z=-\mathcal R$ with $\mathcal J=\begin{bmatrix}\partial\mathbf R_{AB}/\partial x&0\\0&0\end{bmatrix}+\partial(\text{component})/\partial z$.
   The AeroBeams block is analytic. The component block (attachment columns and $\eta$)
   is a central finite difference, so it includes the mass, gyroscopic, moving-CM and
   finite-rotation tangents. A halving line search is used, with tolerance $10^{-8}$.
4. Check the changes in geometry, attachment velocity and load. Relax $z^{(k+1)}=z^{(k)}+\omega_r(z^\star-z^{(k)})$.
5. On convergence, re-evaluate the aerodynamics at the solution and require both the
   load tolerance and the complete residual (10.1). Then commit the wake once.
   On failure, roll back the aerodynamic and structural state.

### 10.3 Initialization

Initialization finds the mean equilibrium at fixed shape. The wakes are developed over
whole revolutions at the current shape, and the revolution-mean loads $\bar{\mathbf F},\bar Q_\eta$
are then imposed in the static form of (6.1). With $\Delta t\to\infty$ and zero rates,
$W=0$ and $r_\eta=K_\eta\eta$, so the springs carry the mean aerodynamic moment and the
gyroscopic terms vanish. The two steps are iterated to convergence. Gyroscopic coupling
becomes active as soon as the carrier or the support moves.

---

## 11. Catalogue of wing–propeller coupling terms

| # | Coupling | Reduced support (eq.) | Beam pylon | In Chang linear model |
|---|---|---|---|---|
| 1 | Installed rigid inertia on wing node (mass, first moment, rotary) | $A$ in $M(\eta)$ (3.2), (5.3) | pylon beam inertia + tip $m$, $J$ (8.1) | $G_W$ |
| 2 | Wing acceleration ↔ pylon modal inertia | $B$, $B^T$ (3.5) | beam joint | $F_W$, $B_P$ |
| 3 | Moving CM, momentum transport, finite carrier rotation | $L(\eta)$, $\dot M$, $\omega_b\times P$, $v_b\times P$ (4.2), (5.3) | intrinsic to beam + (8.1) | absent |
| 4 | Gyroscopic carrier–carrier | $G_{\omega\omega}=-[H]_\times$ (5.4) | $\omega\times H_U$ at tip | `Cs_W` local block |
| 5 | Gyroscopic carrier ↔ pylon | $G_{\omega\eta}=H_{,\eta}$, $G_{\eta\omega}=-H_{,\eta}^T$ | through beam | $H_W$, $D_P$ |
| 6 | Gyroscopic pylon–pylon | $G_{\eta\eta}=h\cos\psi\,J_2$ (5.5) | through beam | skew part of $C_P$ |
| 7 | Support elasticity/damping | $K_\eta,D_\eta$ in $\eta$ rows only | pylon $S_p$ | $K_P$, symmetric part of $C_P$ |
| 8 | Geometric stiffness / large deflection | nonlinear beam + $D$-carried support | nonlinear beam | absent |
| 9 | Kinematic aerodynamic (disk tilt/translation by wing and pylon) | (9.2), (9.3) | (9.3) | finite-angle geometry, linear structure |
| 10 | Load transfer of rotor loads | (9.6): carrier + $Q_\eta$ | hub wrench at tip | modal and pivot wrench |
| 11 | Aerodynamic interference | common UVLM, groups | same | same (when enabled) |
| 12 | Mean-load (trim) coupling | full loads, mean equilibrium | same | rigid-reference load subtraction |

---

## 12. Assumptions, limits and open points

1. **Reduced support.**
   - The $\eta$ kinematics are exact: rotation about the modal center.
   - The intrinsic modal inertia is frozen at $\eta=0$, and the CM moves linearly in $\eta$, so this is a small-relative-deformation model. An angle guard is applied ($|\eta|\le0.35$ rad).
   - The carrier rotation itself is unrestricted.
2. **Calibrated rotor data.** $J_s$, $I_{n\theta}$ and $I_{n\psi}$ come from frequency/stiffness pairs, not from blade geometry. The beam-pylon defaults match static compliance only.
3. **Prescribed spin.** $\Omega$ is constant. There is no shaft degree of freedom, motor or governor, so no torque–spin dynamics. Reversing the rotation physically requires reversing both $h$ and the aerodynamic $R_{\mathrm{spin}}$.
4. **Two time discretizations for the attachment node.** AeroBeams integrates its $(V,\Omega)$ states with its own method. The component uses the Newmark reconstruction (6.2) of $(u_A,p_A)$. The two are consistent but not the same discrete angular velocity.
   A more unified form follows from Section 2.1. The gyroscopic moment is $\dot{\mathcal R}h_b$, which can be written with the element's own rate variables. That would also:
   - give an analytic Jacobian in place of the finite differences;
   - expose the term to AeroBeams linearization and eigenanalysis;
   - allow AeroBeams' generalized-α and BDF2 integrators.
   This is the main recommended formulation improvement.
5. **Aerodynamics.** Inviscid UVLM with finite cores and finite wakes. Blades are rigid. Pylon and nacelle aerodynamics are not modelled.
6. **Mean equilibrium is not a periodic orbit.** Periodic blade-passage forcing remains after initialization. Stability must be inferred from phase-matched perturbation responses (`Studies.jl`) or from a future Floquet/linearized analysis.

---

## 13. The Pazy wing with a windmilling propeller

The Pazy wing (`AB.create_Pazy`) carries one propeller. Sections 13.1–13.6 describe the
rotor and nacelle scaled from Xu's case (`propeller.design = :xu_scaled`). Section 13.7
gives the default Bohnisch-type rotor and its constant-rpm and constant-pitch operation,
13.8 its nacelle, 13.9 the practical rotor and the component nacelle, and 13.10 the
choice of the mount frequency and the pitch pulse. The scaled propeller and its nacelle are
Xu's case (`wing_propeller_aeroelastic/cases/xu_case.jl`, Tables 9.1–9.4) scaled to the
size of the wing. The wing and its tip rod are the native AeroBeams Pazy beam, rebuilt
in the coupling frame. The reference model is `src/PazyReference.jl`, the scaling
`src/PropellerScaling.jl` and the beam `src/PazyWing.jl`. The case file is
`cases/pazy_case.jl`.

### 13.1 Similarity scaling

Three ratios, Pazy over Xu, define the scaling: length $\lambda_L$, speed $\lambda_V$ and
air density $\lambda_\rho$. The defaults are

$$
\lambda_L=\frac{0.55}{5.7}=0.0964912,\qquad \lambda_V=0.55,\qquad
\lambda_\rho=\frac{1.225}{0.96287}=1.27224 .
\tag{13.1}
$$

$\lambda_L$ is the semispan ratio, which also matches the mean chords
(0.0989 m / 1.025 m = 0.0964). $\lambda_V$ takes Xu's 77 m/s to 42.35 m/s, inside the
Pazy tunnel range. $\lambda_\rho$ takes Xu's flight density to sea-level air. Every
other factor follows from dimensional analysis with the advance ratio $J=\pi V/(\Omega R)$
held:

$$
\begin{aligned}
&\text{lengths }(R,\ r_{\mathrm{root}},\ c,\ e,\ d_m):\ \lambda_L,\qquad
\text{time}:\ \lambda_L/\lambda_V,\qquad \text{frequencies, }\Omega:\ \lambda_V/\lambda_L,\\
&m:\ \lambda_\rho\lambda_L^3,\qquad S_P:\ \lambda_\rho\lambda_L^4,\qquad
I_P,\ I_x:\ \lambda_\rho\lambda_L^5,\qquad K:\ \lambda_\rho\lambda_V^2\lambda_L^3,\qquad
F:\ \lambda_\rho\lambda_V^2\lambda_L^2 .
\end{aligned}
\tag{13.2}
$$

The blade count, $J$, the blade-angle law and the damping ratio are unchanged.

| Factor | Value | Factor | Value |
|---|---|---|---|
| frequency $\lambda_V/\lambda_L$ | 5.700 | mass | 1.142962e-3 |
| time $\lambda_L/\lambda_V$ | 0.1754386 | first moment | 1.102858e-4 |
| force | 3.583187e-3 | inertia | 1.064162e-5 |
| | | rotational stiffness | 3.457461e-4 |

With these factors the dimensionless groups of propeller whirl flutter are those of
Xu's case (`propeller_similarity_groups`):

| Group | Xu | Pazy |
|---|---|---|
| $J$ | 1.96 | 1.96 |
| $\omega_m/\Omega$ | 0.27155 | 0.27155 |
| $V/(\omega_m R)$ | 2.29751 | 2.29751 |
| $I_x\Omega/(I_P\,\omega_m)$ | 0.15574 | 0.15494 |
| $I_P/(\rho\pi R^5)$ | 47.161 | 47.405 |
| $m/(\rho\pi R^3)$ | 32.128 | 32.128 |
| $S_P/(mR)$ | −1.20186 | −1.20186 |
| $d_m/R$ | −1.52231 | −1.52231 |

The two groups that differ by 0.5 % contain $I_P$, which is corrected as follows.
A rigid axisymmetric body that contains the rotor has a transverse inertia about its
centre of mass of at least half its polar inertia. Xu's nacelle has

$$
I_{\mathrm{cm}}=I_P-\frac{S_P^2}{m}=0.585\ \mathrm{kg\,m^2}<\frac{I_x}{2}=0.775\ \mathrm{kg\,m^2},
$$

and the scaling keeps this ratio. `rigid_body_correction = true` raises $I_P$ to

$$
I_P=\frac{S_P^2}{m}+\frac{I_x}{2}
\tag{13.3}
$$

($+2.019\times10^{-6}$ kg m², 0.518 %). The stiffness $K=I_P(2\pi f_m)^2$ follows, so
the mount frequency is kept. This matters only for the beam pylon (Section 13.5), whose
nacelle body must be a physical rigid body. Resolved values:

| Quantity | Xu | Pazy |
|---|---|---|
| $R$, root radius, blade chord | 0.762, 0.125, 0.094 m | 73.53, 12.06, 9.070 mm |
| blades, $J$ | 3, 1.96 | 3, 1.96 |
| $V$, $\rho$ | 77 m/s, 0.96287 kg/m³ | 42.35 m/s, 1.225 kg/m³ |
| $\Omega$ | 161.97 rad/s (1547 rpm) | 923.22 rad/s (8816 rpm) |
| $m$ | 43 kg | 0.049147 kg |
| $S_P$ | −39.38 kg m | −4.3431e-3 kg m |
| $I_P$ (about the pivot) | 36.65 kg m² | 3.920345e-4 kg m² (3.900152e-4 before 13.3) |
| $I_x$ | 1.55 kg m² | 1.649451e-5 kg m² |
| $f_m$, $K$ | 7 Hz, 7.09e4 N m/rad | 39.9 Hz, 24.639 N m/rad |
| $\zeta$ | 0.005 | 0.005 |
| pivot $e$, hub $d_m$ | 0, −1.16 m | 0, −0.11193 m |
| station | 1.6 m | node 5, y = 0.153 m (1.6 λ_L = 0.1544 m) |

The station is the Pazy node nearest $\eta=1.6/5.7$. The centre of mass is 88.4 mm
($1.20R$) upstream of the elastic axis. The disk spans y = 0.0795–0.2265 m.

Any value of the `propeller` and `nacelle` groups can be set instead of the scaled one.
A given mass scales the first moment and the two inertias that are left as `nothing` by
$m/m_{\mathrm{scaled}}$ (same centre of mass and radii of gyration); the mount frequency is
kept unless a stiffness is given.

### 13.2 Windmilling blades

The blades have Xu's constant geometric pitch, $\tan\beta(r)\,r=0.75R\tan\beta_{75}$.
With

$$
\tan\beta_{75}=\frac{J}{0.75\pi}\quad(\beta_{75}=39.755^\circ\text{ at }J=1.96),
\tag{13.4}
$$

$\tan\beta(r)=V/(\Omega r)$ at every radius: each blade section lies along the
undisturbed inflow. The isolated rotor then carries no load in the ideal and needs no
shaft torque, so it windmills at the prescribed $\Omega$. Xu tabulates $\beta_{75}=35^\circ$,
a loaded rotor; `beta75_deg` selects it.

The UVLM lattice gives the blade angles at the panel edges. The collocation point of a
panel sees the mean of the edge angles, which exceeds $\beta(r)$ by 0.05–0.2° because
$\beta(r)$ is convex. The isolated windmilling rotor therefore carries a small load,
which falls as $(\Delta r)^2$. Over the first 0.0015 s, with interaction off, the axial hub
force peaks at 0.060 N, against 0.93 N with $\beta_{75}=35^\circ$ (`validation/test_pazy_propeller.jl`).
With the wing, the rotor also responds to the wing upwash and to the motion of the mount.

### 13.3 The Pazy beam in the coupling frame

`create_Pazy(upright = true)` builds the beam with section directors (span, chord forward,
up) in its frame $A$, which maps to $U$ by

$$
R_{U\leftarrow A}=\begin{bmatrix}0&-1&0\\0&0&1\\-1&0&0\end{bmatrix}.
$$

The coupling frame of Section 1.1 has directors (span, chord aft, down). They differ by
the half turn $Q=\operatorname{diag}(1,-1,-1)$ about the span, so the section matrices are

$$
S_b=Q_6\,S_{\mathrm{Pazy}}\,Q_6,\qquad \mathcal I_b=Q_6\,\mathcal I_{\mathrm{Pazy}}\,Q_6,\qquad
Q_6=\operatorname{diag}(1,-1,-1,1,-1,-1).
\tag{13.5}
$$

`pazy_wing_sections` checks $R_{U\leftarrow A}R_0^{\mathrm{Pazy}}Q=R_0^{\mathrm{coupling}}$. The
tip rod stays lumped at the tip node, as `create_Pazy` lumps it. The rebuilt beam has the
natural frequencies of the native one (4.197, 28.61, 42.13, 83.61, 105.3, 164.7 Hz) to
$10^{-8}$; the mass is 0.3566 kg. The native strip-theory surface is not attached: the
UVLM gives all aerodynamic loads.

The rig rotates about its vertical axis, so the angle of attack enters through the
freestream, and the wing is not pitched about its spar. The wing has a wall image across
the root (`wing.symmetric = true`). The rotor is not mirrored: an image rotor would turn
the other way, which the UVLM image does not represent. The disk must therefore stay
clear of the root plane, which is checked.

### 13.4 Rigid pylon

The nacelle is the rigid body of Section 3.5 with $e=0$, $d_m=-0.11193$ m and the
resolved $m$, $S_P$, $I_P$, $K$, $\zeta$ (`rigid_pylon_properties(::PazyReferenceModel)`).
The mount damping is $2\zeta\sqrt{I_PK}$.

### 13.5 Beam pylon

The pylon is an AeroBeams beam of length $L=-(e+d_m)$ from the wing node to the hub. The
nacelle body (motor, nacelle and rotor: its mass, transverse inertia and the spin
momentum) is a `TipRotor` on the pylon node at its centre of mass, station $s_b$. The
beam is stiffened by `rigid_nacelle_factor` (10³) from that node to the hub, so the
body and the hub move as one rigid nacelle. The pylon may carry mass $\mu$ and
rotary inertia $\iota$ per length; the body takes the rest of the rigid-pylon totals:

$$
m_b=m-\mu L,\qquad s_b=\frac{-S_P-\mu L^2/2}{m_b},\qquad
J_t=I_P-\frac{\mu L^3}{3}-\iota L-m_b s_b^2\ \ge\ \frac{I_x}{2}.
\tag{13.6}
$$

The inequality is the rigid-body condition of Section 13.1. With the default massless
pylon $J_t=I_P-S_P^2/m=I_x/2$, so any pylon mass needs a larger $I_P$. The bending
stiffness gives the body on a massless cantilever of length $s_b$ the mount frequency
$\omega_m$:

$$
\det\!\left(\frac{EI}{s_b^3}\begin{bmatrix}12&-6s_b\\-6s_b&4s_b^2\end{bmatrix}
-\omega_m^2\begin{bmatrix}m_b&0\\0&J_t\end{bmatrix}\right)=0
\ \Rightarrow\ EI=0.745399\ \mathrm{N\,m^2}.
\tag{13.7}
$$

The second cantilever frequency is 329.7 Hz. The first mode rotates about a point 0.030 m
upstream of the wing node (0.058 m behind the body), not about the node itself as the rigid pylon does.
The mount damping ratio becomes Kelvin–Voigt damping $\mu_{KV}=2\zeta/\omega_m$ on the
pylon bending. `beam_pylon_nacelle` computes (13.6)–(13.7); the test checks the totals
and the frequency.

### 13.6 Installation and numerics

- Wing: nominal Pazy mesh (15 elements, nodes at the ribs), UVLM 16 × 4 panels.
  Rotor: 6 radial × 2 chordwise panels per blade, blades from the scaled root radius.
- Time step: one 5° azimuth step, $\Delta t=9.4524\times10^{-5}$ s ($U\Delta t/c=0.0405$).
- Wakes: 61 wing rows (2.43 chords) and 72 rotor rows (one revolution).
- One fixed vortex core for every surface, $0.014\,c_{\mathrm{blade}}=0.127$ mm, the
  ratio of the Chang case.
- The scaled mount frequency, 39.9 Hz, lies near the third Pazy mode (42.1 Hz). The Pazy
  wing is not Xu's wing scaled, so Xu's wing-to-mount frequency ratios are not kept;
  only the propeller and nacelle groups are.
- These values are those of the Xu-scaled rotor; the Bohnisch-type rotor of §13.7
  at 8,000 rpm has $\Delta t=1.0417\times10^{-4}$ s, 58 wing wake rows and a 0.32 mm core.
- The unsteady lattice drops the oldest wake row and has no semi-infinite trailing
  vortices, so a retained wake of $L$ chords ends in a starting vortex $L$ chords downstream.
  For the rigid Pazy wing with its wall image ($\alpha=3^\circ$, 16 × 4 panels,
  `validation/check_wing_wake_length.jl`) the steady lift with 2.43 chords is 7.4 % below
  its value with 40 chords; 5, 10 and 20 chords give −2.8, −0.8 and −0.2 %. The default
  keeps 2.43 chords for cost; a flutter boundary should be confirmed with 10 chords.

### 13.7 Bohnisch-type rotor at a constant rpm or a constant pitch

`propeller.design = :bohnisch_blade` (the default) replaces the scaled rotor of §13.1–13.2
by a 6 in rotor ($R=76.2$ mm) with Bohnisch's blade (`src/PazyRotor.jl`): $B$ blades
(4 by default), constant chord $c=0.3R$, blade root at $r_0=0.2R$, and the blade angle

$$
\beta(r)=\beta_{75}+\theta_B(r/R),\qquad
\theta_B(x)=\begin{cases}25-42.5x, & x\le 0.2,\\ 22.5-30x, & x>0.2,\end{cases}
\tag{13.8}
$$

in degrees, with $\theta_B(0.75)=0$ (`get_twist_deg`, as `bohnisch_case.jl`). The nacelle
follows Bohnisch's procedure (§13.8).

The rotor windmills: its mean aerodynamic shaft torque is zero. With $J=V/(nD)=\pi V/(\Omega R)$
and the mean torque coefficient $C_Q=\bar Q/(\rho n^2D^5)$ over one revolution, the
zero-torque blade angle $\beta_w(J)$ solves

$$
C_Q\big(J,\beta_{75}\big)=0 .
\tag{13.9}
$$

In the inviscid, incompressible UVLM, with a core proportional to the blade chord, $C_Q$
depends on $J$, $\beta_{75}$, $B$, $c/R$, $r_0/R$ and the lattice only, so one table
$\beta_w(J)$ serves every rpm and airspeed. `run_windmilling_trim.jl` computes it for the
isolated rotor in axial flow (free wake, case blade panels, core and azimuth step, one
revolution of retained wake, four revolutions marched, the last averaged; secant method
on $\beta_{75}$ to $|C_Q|\le10^{-6}$) and writes `cases/data/pazy_windmilling_trim.csv`,
which is interpolated linearly in the offset from the helix angle,

$$
\beta_w(J)=\varphi_{75}(J)+\delta(J),\qquad \tan\varphi_{75}=\frac{J}{0.75\pi},
\tag{13.9a}
$$

with $\delta$ linear between the rows: $\varphi_{75}$ carries the curvature of $\beta_w(J)$, so
at the default point ($J=1.9685$) the interpolation error is 0.0035° against 0.0245° for a
linear $\beta_w(J)$ (the trimmed value is 40.8497°; that point is also a row of the table).
The inverse $J=\beta_w^{-1}(\beta_{75})$ is found by bisection inside a row interval. The table
is keyed by the blade (design, $B$, $c/R$, $r_0/R$, $P/D$), the blade panels, the core
and the azimuth step and retained wake, so a change of any of them needs a new table.
The two operations are

- `:constant_rpm`: $\Omega$ held, $\beta_{75}=\beta_w(J)$ at the airspeed of the run
  (constant-speed propeller; Bohnisch holds 2500 rpm and trims $\beta_{75}$ the same way);
- `:constant_pitch`: $\beta_{75}$ held, $J=\beta_w^{-1}(\beta_{75})$ and $\Omega=\pi V/(JR)$
  (fixed-pitch propeller, as Xu's and Chang's constant advance ratio). By default
  $\beta_{75}=\beta_w(J_\mathrm{ref})$ with $J_\mathrm{ref}$ from `rpm` and `reference_speed_mps`
  (Bohnisch-type blade), or the blade as built (practical blade, §13.9).

Left unset, the operation is `:constant_rpm` for the Bohnisch-type and Xu-scaled rotors and
`:constant_pitch` for the practical blade: a uniform collective on its helical blade turns
the root past 90° above about 70 m/s at 8,000 rpm. The table spans $J=0.75$–6.

The isolated trim leaves out the wing upwash and the nacelle motion, so the installed rotor
of a coupled run carries a small mean torque (§13.10, shaft torque); the rpm is prescribed
in either case.
For `:xu_scaled`, $\beta_w$ is the ideal helix (13.4).

### 13.8 Nacelle from the rotor and motor masses (Bohnisch's procedure)

`nacelle.model = :bohnisch_masses` (the default) builds the nacelle as Bohnisch's case does
(`bohnisch_nacelle`, `src/PazyRotor.jl`): the rotor, of mass $m_r$, and the motor, of mass
$m_m$, are point masses on the shaft at $x_r$ (the hub) and $x_m$ from the pivot, and the blades
are slender rods from the axis to the tip, so

$$
I_x=\tfrac13 m_rR^2,\qquad
m=m_r+m_m,\qquad S=m_rx_r+m_mx_m,\qquad
I_P=\tfrac12 I_x+m_rx_r^2+m_mx_m^2 .
\tag{13.10}
$$

Bohnisch's values ($R=0.9$ m, $m_r=8.8$ kg, $m_m=25$ kg, $x_r=-0.4$ m, $x_m=-0.3$ m) give
$I_x=2.376$ and $I_P=4.846$ kg m², his tabulated 2.38 and 4.85. For the Pazy rotor, the masses
are Bohnisch's scaled by $(R/0.9\ \mathrm m)^3$ (same density and shape), the hub is 45 mm ahead
of the leading edge and the motor at Bohnisch's $x_m/x_r=0.75$:

| Quantity | Value |
|---|---|
| $m_r$, $m_m$, $m$ | 5.341 g, 15.173 g, 20.514 g |
| $x_r$, $x_m$ | −90.995 mm, −68.246 mm |
| $S$ | −1.5215e-3 kg m |
| $I_P$ about the pivot | 1.2006e-4 kg m² |
| $I_x$ | 1.0337e-5 kg m² |
| $K_P=K_Y$, whirl at 90 m/s at constant rpm (§13.10) | 4.716 N m/rad ($f_m$ = 31.5 Hz) |

The transverse inertia about the centre of mass, $I_P-S^2/m$, exceeds $I_x/2$ by
2.04e-6 kg m², as a rigid body containing the rotor must. The mount stiffness and damping
are those of §13.10 (whirl at 90 m/s, ζ = 0.005); every value can be overridden. `nacelle.model = :xu_scaled`
restores Xu's nacelle, scaled (§13.1).

### 13.9 Practical rotor and component nacelle (configuration B)

The Bohnisch-type rotor is kept as a research benchmark (configuration A). Its solidity,
$\sigma=Bc(R-r_0)/(\pi R^2)=0.306$, is about twice that of small commercial propellers, and
its mass model ($I_x=m_rR^2/3$ with Bohnisch's scaled masses) has no physical blade behind it.
`propeller.design = :practical_blade` is a 6 in fixed-pitch rotor in the range of measured
small propellers (`PAZY_PRACTICAL_BLADE`):

- $B=3$ blades (the smallest isotropic rotor: the whirl equations stay time invariant),
  constant chord $c=0.17R=13.0$ mm, root $r_0=0.15R$ (σ = 0.138);
- a helical blade of geometric pitch $P$, turned by a collective pitch $\Delta\beta$:

$$
\beta(r)=\arctan\frac{P}{2\pi r}+\Delta\beta,\qquad
\beta_{75}=\arctan\frac{P/D}{0.75\pi}+\Delta\beta ,
\tag{13.11}
$$

  with $P/D=2.0$ (6 × 12 in; APC 5×11E and 7×15E have $P/D$ = 2.2 and 2.1). A fixed-pitch
  rotor has $\Delta\beta=0$; the constant-rpm operation trims $\Delta\beta$.

The windmilling condition is the same as (13.9), with the table of this blade. Its two
operations are

- `:constant_pitch`: $\Delta\beta=0$. The rpm of zero torque at the reference airspeed is found
  by a secant iteration on the rpm (`pazy_fixed_pitch_trim`); it fixes $J_0$, and the rotor
  keeps $J_0$ and $\beta_{75}$ at every airspeed, $\Omega=\pi V/(J_0R)$;
- `:constant_rpm`: the rpm is held (8,000 by default) and $\Delta\beta$ is trimmed at each $J=V/(nD)$.

The nacelle (`nacelle.model = :components`, `component_nacelle`) is the rigid body of point
components $k$, each with its own transverse inertia $J_k$ and spin inertia:

$$
m=\sum_k m_k,\qquad S=\sum_k m_kx_k,\qquad I_P=\sum_k\big(J_k+m_kx_k^2\big),\qquad
I_x=\sum_k I_{x,k},
\tag{13.12}
$$

with the parts of `dev/pazy_propeller` (README, part 2): rotor 5.5 g with $I_x=0.21\,m_rR^2$
(tapered blades with a hub; APC inertia files give 0.14–0.21) and $J=I_x/2$; a 2204-class motor,
23 g, 14 mm behind the hub, whose bell spins with the rotor ($1\times10^{-6}$ kg m², an
estimate); a 3 g motor mount; a 6 g fairing from the hub to the leading edge; and the 4 g
moving part of the pivot flexure, 20 mm ahead of the elastic axis. `drive = :unpowered`
replaces the motor and mount by an 8 g bearing hub and a 4 g fairing.

| Quantity | Powered | Unpowered |
|---|---|---|
| $m$ | 41.5 g | 21.5 g |
| $S$ | −2.870e-3 kg m | −1.49e-3 kg m |
| $I_P$ about the pivot | 2.204e-4 kg m² | 1.22e-4 kg m² |
| $I_x$ | 7.706e-6 kg m² | 6.81e-6 kg m² |

### 13.10 Mount stiffness and pitch pulse

The mount stiffness is $K=I_P(2\pi f_m)^2$, with damping $C=2\zeta\sqrt{I_PK}$. By default it
is chosen by the isolated whirl screening of `src/WhirlScreening.jl`: the rigid nacelle on a rigid
wing, with the quasi-steady Houbolt–Reed derivatives and Rodden's corrections (the formulas of
`dev/chang_eigenvalue`),

$$
I_P\ddot{\boldsymbol\eta}+\Big(2\zeta\sqrt{I_PK}\,\mathbf I+h\begin{bmatrix}0&-1\\1&0\end{bmatrix}-\mathbf C_a\Big)\dot{\boldsymbol\eta}
+\big(K\mathbf I-\mathbf K_a\big)\boldsymbol\eta=\mathbf 0,\qquad h=-I_x\Omega,
\tag{13.13}
$$

$\boldsymbol\eta=[\theta,\psi]$, with $\Omega(V)$ from the operation. The signed spin
momentum $h=-I_x\Omega$ is that of the Chang V-g-f model (`Ix = -p.Ix_prop`), the
convention of its Houbolt–Reed derivatives. With it the unstable mode is a backward whirl,
against the spin, as in classical propeller whirl flutter (`isolated_whirl_mode` compares
the sense of rotation of the unstable mode with that of the forward mode in vacuo). The
first version used $+I_x\Omega$, which made the unstable mode a forward whirl and gave wrong
whirl speeds. The whirl speed is the lowest airspeed with an eigenvalue of positive real
part. Without aerodynamic loads the two whirl modes are, with $H=I_x\Omega$,

$$
\omega_{b,f}=\sqrt{\Big(\frac{H}{2I_P}\Big)^2+\omega_m^2}\mp\frac{H}{2I_P},
\qquad \Gamma=\frac{H}{I_P\omega_m}.
\tag{13.14}
$$

The reference mount places isolated whirl at 90 m/s, 5–10 % above the main flutter speed
of the Pazy wing with the nacelle (about 85 m/s, strip theory): the study is the effect of
the propeller and its mount on the wing, with whirl flutter as a further instability. That
needs $K=4.72$ N m/rad for the benchmark at constant rpm ($f_m=31.5$ Hz) and $K=9.91$ N m/rad
for the practical rotor at constant pitch ($f_m=33.7$ Hz), the default operation of each
rotor. The former 12 Hz mount predates the sign correction and is a soft mount, with whirl
at 16.0 m/s for the benchmark. The screening leaves out the wing modes, the wing–rotor
interference and every nonlinearity; the coupled model decides.

`mount_frequency_for_whirl_speed` inverts the screening: for a target airspeed $V_w$ it
bisects $\log f_m$ (50 steps) for the mount at which the largest real part of the
eigenvalues of (13.13) changes sign at $V_w$; the propeller derivatives at $V_w$ are computed
once. The nacelle keys select the mount, in order of precedence: given stiffnesses $K_P$,
$K_Y$; a mount frequency $f_m$; a whirl speed $V_w$ (`whirl_speed_mps`, 90 m/s by default,
`PAZY_WHIRL_SPEED_MPS`; for the Xu-scaled nacelle without a whirl speed, Xu's mount scaled,
39.9 Hz). A stiffness ratio $\kappa$ (`stiffness_ratio`) then multiplies both stiffnesses,
$K=\kappa K_0$, and the damping follows $C=2\zeta\sqrt{I_PK}$; the reported $f_m$ is
$\sqrt{K_P/I_P}/2\pi$. With $\kappa$ the whirl speed of the screening moves with the mount:
a study at fixed $V$ can then compare a soft and a stiff mount about the reference.

For the benchmark at constant rpm the whirl mode is slow (4.9 Hz at 90 m/s): a few m/s
above the crossing its frequency falls below 1 Hz (0.76 Hz at 95 m/s) and its growth rate
rises steeply. The mode is then close to a static divergence of the nacelle, and its sense
of whirl is no longer meaningful.

**Locked mount.** `locked = true` (rigid pylon only) replaces the mount equations of the
coupled residual by $\boldsymbol\eta=\mathbf 0$: the nacelle rotates with the wing node,
while the base wrench of the nacelle (inertia, gyroscopic and aerodynamic moments) still
loads the wing. The pitch pulse then acts as an external moment on the wing node, about the
mount pitch axis carried by that node. It is the reference without a whirl mode.

**Shaft torque.** The history records the shaft torque of each rotor,
$Q=\mathbf M_{\mathrm{hub}}\cdot\mathbf e_x$, the moment of the UVLM blade loads about the hub
projected on the deformed shaft axis ($\mathbf e_x$ of the nacelle rotated by the wing node
and by $\eta$ for the rigid pylon; of the hub node for the beam pylon), with the sign of
the windmilling trim (13.9). `run_speed_sweep` reports its mean over the fit interval and
$C_Q=Q/(\rho n^2D^5)$: the installed rotor windmills where $C_Q\approx0$, and the departure
from the isolated trim measures the wing–rotor interference.

The default pitch pulse scales with the mount: a $\sin^2$ pulse of duration $T_m/6$ and
peak moment $K\theta_s$ ($\theta_s=0.6^\circ$). The response to a short pulse depends only on
$\tau/T_m$, so every mount gets the same peak rotation, about $0.52\,\theta_s\approx0.3^\circ$.

---

## 14. Xu and Bohnisch cases: the nonlinear wing against the linear model

`cases/xu_case.jl` and `cases/bohnisch_case.jl` run the Xu and Bohnisch cases of
`wing_propeller_aeroelastic` on the nonlinear wing. Both models are built from one case
definition, the linear case file (`WingPropellerAeroelastic.create_case`), so that the
nonlinear implementation can be checked against the linear one in the small-motion
limit. The adapter is `src/LinearCaseWing.jl`.

### 14.1 Case data

`linear_case_settings` returns the linear case-file settings with each value of the
nonlinear configuration that is not `nothing`, in the same groups and keys
(`wing`, `propeller`, `structural`, `simulation`, `aerodynamic`, `wake`). Bohnisch's
`trim_condition = :fixed` selects the fixed `beta75_deg`. `build_linear_case_reference`
builds the linear case and takes from it the stations, the blade grids, the rotor speed
of the case's speed law (Xu: constant $J$; Bohnisch: 2500 rpm with the trimmed windmilling
$\beta_{75}$), the mount and the time step of one azimuth step. The wake rows follow the
linear formulas. Xu's wing is tapered with the elastic axis at mid-chord, a straight line
at $x=0.625$ m; the chord and leading edge are interpolated between the stations.

### 14.2 Beam sections

The linear wing is an Euler–Bernoulli beam with out-of-plane bending, torsion and
in-plane and axial stiffness raised by `inactive_stiffness_multiplier`. Its AeroBeams
sections, in the axes (span, chord aft, down), are, per element,

$$
S=\operatorname{diag}(EA,\ GA,\ GA,\ GJ,\ EI_{\mathrm{out}},\ EI_{\mathrm{in}}),\qquad
\mathcal I=\begin{bmatrix}m\,I_3&-m[\xi]_\times\\ m[\xi]_\times&\operatorname{diag}(I_\alpha,\ \epsilon I_\alpha,\ I_\alpha)\end{bmatrix},
\qquad \xi=(0,\ d,\ 0),
\tag{14.1}
$$

with $GA=10^{12}$ (the Euler–Bernoulli limit), $d$ = `cg_offset_chord` (centre of
mass aft of the elastic axis), $I_\alpha$ the torsional inertia about the elastic axis
and $\epsilon=10^{-4}$ the rotary inertia of the bending slope. Values given at the nodes
are averaged per element. The linear wing damping $C=\beta K$ becomes Kelvin–Voigt
damping $\mu=\beta$ on the axial, torsion and bending strains, which is the same damping
in the linear limit; the shear strains, absent from the linear beam, are undamped.
The beam lies on the elastic axis, with the stations of the linear case. AeroBeams
rounds node coordinates to $10^{-8}$ of the shortest element, about $10^{-9}$ m here.

### 14.3 Mount and rotor

The mount is the rigid pylon of Section 3.5, with the mass $m$, first moment $S_P$ and
inertia $I_P$ about the pivot, the springs and the damping ratio of the linear case, the
pivot $e$ = `pivot_offset` and the hub $d_m$ = `hub_offset`. `rigid_pylon_properties`
checks that the linear blocks `pitch_cross_inertia`, `wing_pitch_first_moment` and
`wing_pitch_inertia` are those of (3.11). For Bohnisch, $e=-0.2$ m, $d_m=-0.4$ m (the
rotor centre of mass), $m=33.8$ kg, $S_P=-11.02$ kg m, $I_P=4.85$ kg m². His yaw rows
are zero in the linear model, whose wing does not bend in plane; here they equal the
pitch rows (axisymmetric nacelle). Only the rigid pylon is offered: Xu's nacelle has
$I_{\mathrm{cm}}<I_x/2$ (Section 13.1) and Bohnisch's pivot is off the elastic axis, so
neither has the beam-pylon body of Section 13.5.

The linear model sizes the vortex core of each segment from its length and chord. The
nonlinear interface needs one fixed core, `chord_core_factor` × blade chord (1.88 mm for
Xu, 5.4 mm for Bohnisch), which is also written into the linear settings so that both
models use it.

### 14.4 What still differs

- The AeroBeams element (constant section, finite shear stiffness, mid-element inertia)
  against the cubic Hermite element with consistent mass.
- Geometric nonlinearity and finite rotations; exact gyroscopic terms of the spinning
  rotor on the moving carrier (Section 5).
- Bohnisch's yaw rows (Section 14.3).
- Time integration: AeroBeams' first-order trapezoidal rule, against Newmark in the
  linear model. `validation/compare_linear_model.jl` runs the linear model with the
  trapezoidal rule ($\alpha=0$) and strong coupling.

### 14.5 Verification

`validation/compare_linear_model.jl` (2026-12-17) gives the following.

Dry wing frequencies (Hz), linear Hermite beam / AeroBeams beam:

| Case | Mode 1 | Mode 2 | Mode 3 | Mode 4 |
|---|---|---|---|---|
| Xu | 2.882 / 2.884 | 16.68 / 16.69 | 18.06 / 18.24 | 46.58 / 46.70 |
| Bohnisch | 5.787 / 5.790 | 11.29 / 11.29 | 30.55 / 30.53 | 39.98 / 39.97 |

The largest difference among the first four modes is 0.97 % (Xu, mode 3); Bohnisch's
modes 5 and 6 differ by 0.8 % and 1.6 %.

Response to the nacelle pitch pulse (500 N m, unloaded start); peak linear / nonlinear,
and the RMS of the difference relative to the linear peak:

| Case, duration | Mount pitch (deg) | Mount yaw (deg) | Tip deflection, down (mm) | Tip twist, nose up (deg) |
|---|---|---|---|---|
| Xu, 0.3 s | 0.2086 / 0.2068, 3.7 % | 0.0742 / 0.0741, 0.3 % | 3.276 / 3.193, 3.3 % | 0.373 / 0.372, 2.5 % |
| Bohnisch, 0.15 s | 0.2029 / 0.2003, 9.2 % | 0.1068 / 0.0985, 9.3 % | 9.727 / 9.423, 8.8 % | 0.178 / 0.223, 13 % |

For Xu the two models overlap over the whole record; the mount pitch period is
0.0733 s (linear) and 0.0736 s (nonlinear). For Bohnisch the pulse response (the
first 0.05 s) overlaps as well. Afterwards the slow wing response to the mean load
separates: at 0.15 s the nonlinear tip deflection is 1.2 mm smaller and the twist
0.07° larger. The nacelle yaw rows, which differ between the two models (Section
14.3), are one candidate cause; the separation has not yet been traced.
