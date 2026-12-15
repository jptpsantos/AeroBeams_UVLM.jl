# Wing–propeller coupling with a geometrically nonlinear beam: formulation

This document derives the equations implemented in `chang_aerobeams_coupled` for a
propeller (pylon + spinning rotor) mounted on a geometrically nonlinear AeroBeams
wing, with both lifting systems represented in one UVLM. It states every coupling
term between the wing and the propeller, shows where each comes from, and shows that
the linear Chang model (`chang_linear_aeroelastic`) is recovered as the small-motion
limit. Source locations are given as `file:function`, relative to this folder.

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

The defaults in `chang_aerobeams_case.jl` are $e=0$, Chang's pylon and rotor masses (so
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

`test_reduced_rotor.jl` checks this reduction numerically, block by block.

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

The solution is partitioned and strong (`solve!(::ChangAeroBeamsProblem)`).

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
