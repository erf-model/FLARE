
.. _sec:TowerFrame:

Lattice tower frame model
=========================

The frame model (``Structures/Towers/ERF_Frame.H``) is a linear,
three-dimensional finite-element model of a lattice tower: every member is a
two-node beam with six degrees of freedom per node, the base joints are fixed
or stand on six-component springs, and the static response to nodal loads and
gravity, the natural modes and the time response are solved in double
precision (``ERF_Frame.H``, ``ERF_FrameDynamics.H``). Its element stiffness and
mass, local axes, section properties, concentrated masses and gravity loads
follow OpenFAST's SubDyn module, and it reads SubDyn input files, so that a tower
described for SubDyn has the same stiffness and natural frequencies in ERF.
A tower type that gives ``conductors.<type>.frame_file``, or generates its
frame with ``conductors.<type>.frame_panels`` (section "Generated lattice
towers"), stands on this frame in a run (section "Coupling to the conductor
lines"); without either, towers use the one-mode tower (``ERF_TowerDynamics.H``,
``conductors.<type>.frequency``). With the members' design data, every
member is checked against its strength in tension and compression (section
"Member checks", ASCE 10-15), and the steel can be set at a temperature that
lowers its stiffness and strength (section "Steel at temperature", EN 1993-1-2).
A type with ``conductors.<type>.structure = pole`` is a tubular steel pole on
one foundation, on the same frame model; its members are checked in bending
(section "Tubular steel poles", ASCE/SEI 48-19). A type with
``structure = concrete_pole`` is a hollow prestressed concrete pole, checked on its
ultimate moment and heated by a fire (section "Concrete poles"). A type with
``structure = wood_pole`` is a solid wood pole, checked on its bending strength
and charred by a fire (section "Wood poles").

Conventions
-----------

This section fixes the frame, units and ordering every other section uses.

- Coordinates are those of the input file, in m, with :math:`z` up; gravity acts
  along :math:`-z`.
- Every node has six degrees of freedom in the order :math:`u_x, u_y, u_z` (m),
  then rotations :math:`\theta_x, \theta_y, \theta_z` (rad). Loads use the same order:
  forces (N), then moments (N m). Node :math:`n` (0-based) holds degrees of
  freedom :math:`6n` to :math:`6n+5`.
- Nodes are the joints in input order, then the interior nodes of members that
  are divided into more than one element (SubDyn's ``NDiv``), member by member,
  from the member's first joint towards its second.

Elements
--------

This section gives the element stiffness and its axes.

An element of length :math:`L` (m) from node :math:`a` to node :math:`b` has
local axes :math:`(x, y, z)` with :math:`z` along the element. As SubDyn's
``GetDirCos`` builds them, with :math:`(\Delta x, \Delta y, \Delta z)` the
element's extent and :math:`\Delta_{xy} = \sqrt{\Delta x^2 + \Delta y^2}`:

.. math::

   \hat x = \left(\frac{\Delta y}{\Delta_{xy}}, -\frac{\Delta x}{\Delta_{xy}}, 0\right), \quad
   \hat y = \left(\frac{\Delta x \Delta z}{L \Delta_{xy}}, \frac{\Delta y \Delta z}{L \Delta_{xy}}, -\frac{\Delta_{xy}}{L}\right), \quad
   \hat z = \frac{(\Delta x, \Delta y, \Delta z)}{L},

so a horizontal element has a horizontal :math:`\hat x`. A vertical element
pointing up has the frame's axes; one pointing down has :math:`\hat y` and
:math:`\hat z` reversed. The member's spin (SubDyn's ``MSpin``, degrees on input)
then turns :math:`\hat x` and :math:`\hat y` about :math:`\hat z`.

In its local axes the element is SubDyn's ``ElemK_Beam``: an Euler-Bernoulli
beam (``FEMMod`` 1), or a Timoshenko beam (``FEMMod`` 3) whose bending terms carry
the shear factors

.. math::

   \Phi_x = \frac{12 E I_{yy}}{G \kappa_x A L^2}, \qquad
   \Phi_y = \frac{12 E I_{xx}}{G \kappa_y A L^2},

where :math:`E` and :math:`G` are the Young's and shear moduli (Pa), :math:`A` the
area (m\ :sup:`2`), :math:`I_{xx}` and :math:`I_{yy}` the second moments about the local
:math:`x` and :math:`y` axes (m\ :sup:`4`) and :math:`\kappa_x A`, :math:`\kappa_y A` the
shear areas along local :math:`x` and :math:`y`. :math:`\Phi_x` softens bending in the
local :math:`x`-:math:`z` plane, :math:`\Phi_y` in the :math:`y`-:math:`z` plane;
both are 0 for Euler-Bernoulli beams. The axial stiffness is :math:`EA/L` and the
torsional stiffness :math:`G J_t / L`, with :math:`J_t` the torsion constant
(m\ :sup:`4`). The element's stiffness in the frame's axes is
:math:`T K_\mathrm{local} T^T`, with :math:`T` four copies of the direction cosine
matrix on its diagonal.

Sections
--------

This section gives the beam properties of each of SubDyn's three cross-section
tables, as SubDyn's ``SetElementProperties`` derives them.

.. list-table::
   :header-rows: 1
   :widths: 15 55 30

   * - Shape
     - Properties
     - Timoshenko shear coefficient
   * - Circular (1c)
     - :math:`D, t` (m): :math:`A`, :math:`I_{xx} = I_{yy}`, :math:`J_t = J_0 = 2 I_{xx}`; :math:`t = 0` is solid
     - Steinboeck et al. (SubDyn theory manual, eq. 13) with the diameter ratio :math:`(D-2t)/D`, so 1 for a
       solid section, as SubDyn takes it
   * - Rectangular (1r)
     - :math:`S_a` along local :math:`x`, :math:`S_b` along local :math:`y`, :math:`t` (m):
       :math:`I_{xx} = S_a S_b^3/12`, :math:`I_{yy} = S_a^3 S_b/12`, less the hollow; :math:`J_t` for a solid or
       a thin-walled section
     - solid: :math:`10(1+\nu)/(12+11\nu)`; hollow: SubDyn's thin-wall formula; :math:`\nu = E/(2G) - 1`
   * - Arbitrary (4)
     - :math:`A, A_{sx}, A_{sy}, I_{xx}, I_{yy}, J_0, J_t` as given
     - :math:`\kappa_x = A_{sx}/A`, :math:`\kappa_y = A_{sy}/A`

:math:`J_0` (the polar moment) enters only the rotary inertia; the stiffness uses
:math:`J_t`. A lattice tower's angle members are best given as arbitrary sections,
with their principal axes set by the spin.

Supports and gravity
--------------------

This section describes the boundary conditions and the loads from weight.

A support (SubDyn's base reaction joint) fixes any of its joint's six degrees
of freedom (flag 1) and leaves the others free (flag 0). The free ones may stand
on a symmetric 6 x 6 spring read from the row's SSI file: the 21 entries of its
upper triangle, column by column, named ``Kxx Kxy Kyy Kxz Kyz Kzz Kxtx Kytx Kztx
Ktxtx Kxty Kyty Kzty Ktxty Ktyty Kxtz Kytz Kztz Ktxtz Ktytz Ktztz`` (N/m, N/rad,
N m/rad), each line holding a value then its name.

The weight of an element, :math:`w = \rho A g` per length (N/m), is applied as
SubDyn's ``ElemG`` applies it: :math:`-wL/2` along :math:`z` at each node and the end
moments of a uniformly loaded fixed-fixed beam, :math:`\pm (L^2/12)\,\hat e \times \mathbf q`
with :math:`\hat e` the element's axis and :math:`\mathbf q = (0, 0, -w)`: of magnitude
:math:`w L^2 \sin\alpha / 12` for an element at :math:`\alpha` to the vertical (the
part of the weight across it), about a horizontal axis. With these consistent loads the nodal displacements of a
uniformly loaded beam are exact. A concentrated mass adds its weight at its joint
and the moment of that weight about the joint when its centre is offset.

Solution
--------

This section states what a static solve returns and in which frame.

The stiffness of the free degrees of freedom, springs included, is factored once
by a dense Cholesky factorisation. A degree of freedom that nothing holds stops
the factorisation; the frame is refused with a message naming that degree of
freedom and its joint (for example "the rotation about z of joint 2").
A solve returns:

- the displacement of every degree of freedom (m, rad), in the frame's axes;
- each support's reaction, the force and moment on the frame by the ground at
  its joint (N, N m), in the frame's axes, springs included;
- each element's end forces, the forces and moments on the element at its first
  node and then at its second (N, N m), in the element's local axes: the axial
  force (tension positive) is the local :math:`z` force at the second node.

The model is linear: no geometric (stress) stiffness and no large rotations,
as in SubDyn's beams.

Mass
----

This section gives the mass matrix the modes and the time response use.

An element's mass is SubDyn's ``ElemM_Beam``: the consistent mass of the cubic
beam, :math:`\rho A L` in translation, the rotary inertia of the cross-section
(:math:`\rho I_{xx}`, :math:`\rho I_{yy}`) and the torsional inertia :math:`\rho J_0 L`,
rotated to the frame's axes as the stiffness is. A concentrated mass adds
SubDyn's rigid-body matrix at its joint: the mass :math:`m` at the offset
:math:`\mathbf r = (x, y, z)` of its centre from the joint, with the inertia tensor
entries :math:`J_{xx}, J_{yy}, J_{zz}, J_{xy}, J_{xz}, J_{yz}` about its centre,

.. math::

   M_{66} = \begin{pmatrix} m I & -m [\mathbf r]_\times \\ m [\mathbf r]_\times & J + m (|\mathbf r|^2 I - \mathbf r \mathbf r^T) \end{pmatrix},

with :math:`[\mathbf r]_\times` the cross-product matrix of :math:`\mathbf r`. A support's SSI
file adds its 6 x 6 mass (entries ``Mxx`` ... ``Mtztz``, in the order of the
stiffness entries) to the support's joint.

Natural modes
-------------

This section describes how the lowest natural modes are found and checked.

``frame_modes`` finds the lowest :math:`p` solutions of
:math:`K \boldsymbol\phi = \omega^2 M \boldsymbol\phi` on the free degrees of freedom by
subspace iteration with :math:`q = \max(2p, p + 8)` trial vectors (Bathe): each
iteration solves :math:`K Y = M X` with the factored stiffness and solves the
projected :math:`q \times q` problem by Jacobi rotations, through the projected
stiffness so that a degree of freedom without mass gives an infinite frequency
instead of a singular matrix. The iteration stops when the first :math:`p + 1`
eigenvalues change by less than :math:`10^{-12}` of themselves. A Sturm sequence
count then checks that no mode was missed: the number of negative pivots of
:math:`K - \sigma M`, :math:`\sigma` between the :math:`p`-th and the next
eigenvalue, must be :math:`p`. The modes are returned with their frequencies (Hz)
and their shapes, mass-normalised (:math:`\boldsymbol\phi^T M \boldsymbol\phi = 1`) on
every degree of freedom (0 on the fixed ones).

Time response
-------------

This section gives the time integration and its properties.

``FrameDynamics`` advances :math:`M \ddot{\mathbf u} + C \dot{\mathbf u} + K \mathbf u = \mathbf f(t)`
by Newmark's average-acceleration method (:math:`\beta = 1/4`, :math:`\gamma = 1/2`)
with Rayleigh damping :math:`C = a_0 M + a_1 K`. Over a step :math:`h` (s), with the
loads at the end of the step,

.. math::

   \left(K + \tfrac{2}{h} C + \tfrac{4}{h^2} M\right) \mathbf u_{n+1} =
   \mathbf f_{n+1} + M\left(\tfrac{4}{h^2} \mathbf u_n + \tfrac{4}{h} \dot{\mathbf u}_n + \ddot{\mathbf u}_n\right)
   + C\left(\tfrac{2}{h} \mathbf u_n + \dot{\mathbf u}_n\right),

   \ddot{\mathbf u}_{n+1} = \tfrac{4}{h^2} (\mathbf u_{n+1} - \mathbf u_n) - \tfrac{4}{h} \dot{\mathbf u}_n - \ddot{\mathbf u}_n, \qquad
   \dot{\mathbf u}_{n+1} = \dot{\mathbf u}_n + \tfrac{h}{2} (\ddot{\mathbf u}_n + \ddot{\mathbf u}_{n+1}).

The effective stiffness on the left is factored once per step size. The method
is unconditionally stable and second-order accurate and adds no numerical
damping: an undamped free vibration keeps its energy
:math:`\tfrac12 \dot{\mathbf u}^T M \dot{\mathbf u} + \tfrac12 \mathbf u^T K \mathbf u` exactly, and a
mode of angular frequency :math:`\omega` advances by the phase
:math:`2 \arctan(\omega h / 2)` per step (a period lengthened by about
:math:`(\omega h)^2/12`). ``rayleigh_coefficients`` gives :math:`a_0` (1/s) and
:math:`a_1` (s) for damping ratios at two frequencies; a mode of angular frequency
:math:`\omega` then has the ratio :math:`(a_0/\omega + a_1 \omega)/2`. A run starts at rest
in static equilibrium, or from a given displacement and velocity (the
acceleration then follows from the equation of motion), and its state (the
time, displacement, velocity and acceleration) can be saved and restored.

Coupling to the conductor lines
-------------------------------

This section describes how a tower in a run stands on the frame
(``ERF_FrameTower.H``), behind the same interface as the one-mode tower.

- Axes: the frame file's coordinates are tower-local, origin at the centre of
  the tower's base on the terrain, :math:`x` along the line
  (:math:`(a_y, -a_x, 0)` for the cross-arm direction :math:`\mathbf a`), :math:`y`
  along the cross-arm, :math:`z` up. Every load and motion is turned between
  these axes and ERF's.
- Links: each drag node of the tower (the equivalent lattice that takes the
  wind, as for any tower) and each line attachment is tied rigidly to its four
  nearest frame nodes, or to one node it lies on, never to the crossings of
  diagonals, so a panel's wind acts at its leg joints: on a generated frame
  every joint but the crossings, on a frame from a file every joint a member
  within 20 degrees of the vertical or the horizontal meets (a leg, a chord or
  a strut). The frame has one interface joint, its cross-arm's centre, which must
  stand within half the cross-arm's face depth of the tower's cross-arm height:
  a frame built for another cross-arm height is refused (a line sharing the
  tower may hang at any height on it). A force :math:`\mathbf F` at the
  point :math:`\mathbf p` is shared as
  :math:`\mathbf F_i = \mathbf F/n + \mathbf w \times \mathbf d_i`, with :math:`\mathbf d_i` the
  node's offset from the nodes' centroid :math:`\mathbf c`,
  :math:`\mathbf w = I^+ ((\mathbf p - \mathbf c) \times \mathbf F)`,
  :math:`I = \sum (|\mathbf d_i|^2 1 - \mathbf d_i \mathbf d_i^T)` and :math:`^+` the
  pseudo-inverse: the force and its moment are kept. The point moves as the
  adjoint, :math:`\mathbf u_p = \bar{\mathbf u} + \boldsymbol\theta \times (\mathbf p - \mathbf c)`,
  :math:`\boldsymbol\theta = I^+ \sum \mathbf d_i \times (\mathbf u_i - \bar{\mathbf u})`, so
  the links do no work. Every drag node and attachment must lie within the
  type's ``base_width`` of a frame node, and the frame must stand on four
  supports at :math:`z = 0`, one per quadrant of the base, which give the four
  legs.
- Motion: the frame moves about its static equilibrium under its own weight,
  so the cross-arm starts where the lines were built. Each coupling step
  advances it under the drag and the lines' mean pull over that step, both
  held over it, by the implicit midpoint rule (Newmark's method started from
  the acceleration the held loads give). The frame then takes from the lines
  the work they give up as MoorDyn moves the cross-arm at a constant velocity
  (to the coupling tolerance), so the exchange gains no energy from motions the
  coupling step does not resolve, such as the frame's stiff local modes under
  the insulator strings' axial modes (about 45 Hz). The footings' reactions are those under the held loads. The coupling resolves the frame's
  first natural frequency, and Newmark's method integrates the higher modes
  stably. The members' drag is held from the start of each coupling step, so the frame's
  ``damping_ratio`` must be positive (its modes above about 6 times the first
  frequency would otherwise grow under the drag). The type's ``damping_ratio`` sets
  the Rayleigh damping at the first natural frequency and at ten times it;
  between the two the damping ratio is lower, down to 0.575 times it at
  :math:`\sqrt{10}` times the first frequency, where the second sway, torsion
  and cross-arm modes often lie.
- Footings: the reactions at the four supports are those under the weight
  plus :math:`K\mathbf u + a_1 K \dot{\mathbf u} + M\ddot{\mathbf u} - \mathbf f` at their
  nodes, with :math:`K` and :math:`M` those of the members and concentrated masses only
  (the mass-proportional damping excluded). A support spring's force is part of
  its support's reaction, as in the static solve; at a support on springs the
  reaction so found also holds the springs' share of the stiffness-proportional
  damping, the support mass's inertia and the mass-proportional damping at that
  node. Their resultant gives the base shear and
  the overturning moment, and each support's upward reaction is its leg's
  compression. Before the first step the footings take the static reactions
  under the tower's present loads.
- Restart: a frame's state for a checkpoint (``state()`` and ``set_state()``)
  is its Newmark state, its last loads and its members' temperatures;
  ``restart_mismatch()`` refuses a restart whose ``steel_temperature`` gives
  other temperatures, naming the tower. With ``conductors.thermal.towers`` the
  conductor model does not ask it: the saved temperatures are the fire's, and
  ``set_state()`` rebuilds the frame at them. A frame checkpointed before its first
  step restarts with the static footings, as the run that wrote it had them.

Generated lattice towers
------------------------

This section describes the frame ERF builds from a tower type's dimensions when
the type gives ``conductors.<type>.frame_panels`` (``ERF_LatticeFrame.H``), in
the tower-local axes of the previous section. Every member is an equal-leg
angle, one Euler-Bernoulli element per member, steel with
:math:`E = 200` GPa, :math:`G = 77` GPa, :math:`\rho = 7850` kg/m\ :sup:`3` and the
type's ``yield_strength`` (345 MPa by default).

- Shaft: four legs from the base corners, :math:`(\pm b/2, \pm b/2, 0)` with
  :math:`b` the ``base_width``, tapering linearly to ``top_width`` at the
  cross-arm's height :math:`H` (the height the tower's line hangs at); the peak,
  when ``peak`` > 0, continues at ``top_width`` to :math:`H` + ``peak``. Levels:
  ``frame_panels`` equal panels from the ground to the cross-arm's bottom,
  :math:`H` minus its depth (``arm_depth``, or ``top_width`` when that is 0), then
  the cross-arm's top, then the peak's, in equal panels no taller than the
  shaft's. Horizontal struts join the corners of every level above the ground.
- Faces: ``bracing = crossed`` (the default) puts two diagonals on every panel
  face, bolted where they cross, so each half is a member; the struts are then
  redundant members. ``bracing = single`` puts one diagonal per face,
  alternating in direction from panel to panel.
- Cross-arm: on each side a truss of four chords from the shaft's corners at the
  cross-arm's top and bottom to its tip, :math:`(0, \pm L_a/2, H)` with :math:`L_a` the
  ``arm_length``, in panels about as long as the cross-arm is deep, with a frame of four struts and
  a diagonal at each inner station and a diagonal on each face of every panel
  but the last. The tower's drag model takes the same shape: its cross-arm's
  face is ``arm_depth`` deep over the shaft and tapers to the tips
  (``ERF_Tower.H``), so the drag nodes tied to this truss carry the
  area of its side view.
- Loads: the tower's drag and its lines' pull are tied to every joint but the
  crossings of diagonals, which only the diagonals' bending holds out of their
  face; a panel's wind acts at its leg joints, as lattice tower analyses apply it.
- Hanger: a joint at the cross-arm's centre, :math:`(0, 0, H)`, where a line that
  hangs at the tower's centre is attached, joined to the four corners at the
  cross-arm's top and the four at its bottom; it is SubDyn's interface joint.
- Supports: the four base corners, fixed.
- Sizes: the legs and the cross-arm's chords are ``leg_angle`` (leg width and
  thickness, m), every other member ``brace_angle``. An angle :math:`b \times t`
  without its root fillet has the area :math:`t(2b - t)`, the principal second
  moments of its two legs as rectangles meeting at the heel, the torsion constant
  :math:`(2b - t)t^3/3` and the least radius of gyration :math:`r_v`. The major
  principal axis is the angle's axis of symmetry, and each angle is turned
  (``MSpin``) so that it lies as on a tower: a leg's, or a cross-arm chord's,
  towards the corner it stands on, between its two faces' normals, and a face
  member's at 45 degrees to its face, one leg flat on the face and the other
  standing out of it, the flat leg towards the face's line of symmetry (or down,
  or out along the cross-arm, for a member centred on it), so that mirror images
  in the tower's planes of symmetry are turned alike (``angle_principal_axes``,
  the default). The faces are the
  true planes: the shaft's lean in with its taper, and the cross-arm's bottom
  and sides slope to its tip. The hangers and the stations' inner diagonals keep
  ``MSpin`` 0, as does every member with ``angle_principal_axes = false``, whose
  major axes then lie as SubDyn's default orientation puts them (for a tapering
  leg, horizontal and across its corner, so the weak axis points to the corner).
- Design data: the legs and chords are legs (bolted in both faces); every other
  member is bracing, or redundant for the struts between crossed diagonals,
  bolted by one leg with a normal framing eccentricity at both ends and no
  rotational restraint. The net area is the gross area (``NetArea`` 1): the
  tension checks take no bolt holes, which a member file can give (a typical
  bolted angle has 0.85).

One frame is built per tower type and cross-arm height (to the millimetre), for
the first tower of that height, and shared by the others, which share its first
natural frequency too. The frame's stiffness and mass are dense matrices held on
every rank, so a frame (generated or read) may have at most 6000 free degrees of
freedom, about 120 panels with crossed bracing (48 free degrees of freedom a
panel; single bracing, 24 a panel, stays below it up to the 200 panels
``frame_panels`` allows); a larger one is refused. It is written to
``<diagnostics_dir>/frame_<tower>.dat`` as a SubDyn input file, which SubDyn's
driver reads to the same stiffness, and its design data to
``frame_<tower>_members.dat`` in the member file layout of the next section.

Member checks
-------------

This section describes the strength check of every member
(``ERF_MemberChecks.H``), following ASCE 10-15 (Design of Latticed Steel
Transmission Structures) for angle members. A frame from ``frame_file`` is
checked when the type also gives ``member_file``; a generated frame always is.

- Forces: a member's elements' end forces in their local axes, at present: those
  under the frame's weight plus :math:`K_e(\mathbf u + a_1 \dot{\mathbf u})` of its
  motion (the elastic and the stiffness-proportional damping forces), or the
  static forces under the tower's present loads before the first step. The
  member's tension :math:`T` and compression :math:`C` are the largest along it.
- Slenderness: :math:`L/r` with :math:`L` the member's length joint to joint and
  :math:`r` the angle's :math:`r_v` (or, for a member that is not an angle, the
  least of its section's). Legs take :math:`KL/r = L/r`. Bracing and redundant
  members take, for :math:`L/r \le 120`, :math:`L/r` (concentric at both ends,
  curve 1), :math:`30 + 0.75 L/r` (eccentric at one end, curve 2) or
  :math:`60 + 0.5 L/r` (eccentric at both, curve 3); beyond 120, :math:`L/r`
  (unrestrained, curve 4), :math:`28.6 + 0.762 L/r` (partly restrained at one
  end, curve 5) or :math:`46.2 + 0.615 L/r` (at both, curve 6). The limits are
  :math:`L/r \le 150` for legs and :math:`KL/r \le 200` for bracing and 250 for
  redundant members; a member over its limit is flagged.
- Local buckling: an angle leg's :math:`w/t = (b - t)/t` against
  :math:`(w/t)_1 = 80\sqrt{E/F_y}/\sqrt{29000}` and
  :math:`(w/t)_2 = 144\sqrt{E/F_y}/\sqrt{29000}` (ASCE 10-15's
  :math:`80\psi/\sqrt{F_y}` and :math:`144\psi/\sqrt{F_y}`, written for any units and
  any :math:`E`, equal to them at :math:`E` = 29000 ksi): the yield stress stands up to
  :math:`(w/t)_1`, then :math:`F_{cr} = [1.677 - 0.677 (w/t)/(w/t)_1] F_y` up to
  :math:`(w/t)_2`, then :math:`F_{cr} = 0.0332 \pi^2 E/(w/t)^2`. :math:`w/t > 25` is flagged.
- Compression: :math:`F_a = [1 - (KL/r)^2/(2 C_c^2)] F_{cr}` up to
  :math:`C_c = \pi\sqrt{2E/F_{cr}}`, then :math:`\pi^2 E/(KL/r)^2`, on the gross area.
- Tension: :math:`F_y` on the net area (``NetArea`` times the gross area), or
  :math:`0.9 F_y` for an angle bolted by one leg.
- Utilisation: :math:`\max(T/(F_t A_n), C/(F_a A))`, 1 at the design strength. The
  strengths are nominal and the loads those computed, without load factors.
  Bending of the members, which the frame carries at its rigid joints, is not
  checked: ASCE 10-15's effective slenderness accounts for the end
  eccentricities of bolted angles.

A member file has one row per frame member, blank lines and lines starting with
``#`` or ``!`` skipped::

    # MemberID  Role  Fy(Pa)  b(m)  t(m)  NetArea(-)  Bolted  Ends  Restraint
    1  leg      3.45e8  0.15  0.012  0.85  both  concentric  none
    61 bracing  3.45e8  0.09  0.007  0.85  one   both        none

``Role`` is ``leg``, ``bracing`` or ``redundant``; ``Bolted`` is ``one`` or
``both`` (the angle's legs bolted at its ends); ``Ends`` is ``concentric``,
``one`` or ``both`` (the ends with a normal framing eccentricity, curves 1 to 3);
``Restraint`` is ``none``, ``one`` or ``both`` (the ends partly restrained
against rotation, curves 4 to 6). ``b = t = 0`` marks a member that is not an
angle. An angle's area must be within 10 % of its frame section's, so that the
strength and the stiffness describe the same member.

Tubular steel poles
-------------------

This section describes a tubular steel pole as a tower type
(``conductors.<type>.structure = pole``; ``ERF_PoleFrame.H``, ``ERF_PoleChecks.H``).
The pole uses the same frame model, loads, time integration and coupling as a
lattice tower. Its frame, member checks, foundation, drag and heated section
differ, as the paragraphs below describe.

**Frame.** The shaft is a tube of constant wall thickness :math:`t` whose outside
diameter :math:`D_o` (across the flats of a polygon) tapers linearly from
``base_width`` at the ground to ``top_width`` at the cross-arm's height
:math:`H`; above it the peak keeps ``top_width``. The shaft is cut into
``segments`` beams of equal length. Each beam is prismatic and has the section
at its mid-height,

.. math::

   D_{o,i} = D_b + (D_t - D_b)\,\frac{i - 1/2}{n}, \qquad i = 1, \dots, n ,

with :math:`D_b` and :math:`D_t` the base and top diameters and :math:`n` the number
of segments. A step of the diameter larger than 30 % of the top diameter is
refused: :math:`(D_b - D_t)/n \le 0.3\,D_t`. The cross-arm is a round tube (``arm_tube``) from tip to tip through
the shaft's top joint, with one joint between the shaft and each tip. The one
support is the base centre, fixed in all six directions; soil flexibility and
embedment are not modelled.

**Sections.** A section's properties are those of a thin wall on its mid-line,
with :math:`D = D_o - t` the mean diameter across the flats, :math:`n_s` the number
of sides and :math:`\beta = \tan(\pi/n_s)`:

.. math::

   A = n_s \beta\, D t, \qquad
   I = n_s \beta\, D^3 t \left(\frac{1}{8} + \frac{\beta^2}{24}\right), \qquad
   J = \frac{n_s \beta\, D^3 t}{4}, \qquad
   c = \frac{D_o}{2\cos(\pi/n_s)}, \qquad
   w = \beta\,(D_o - 2t - 2 r_b) .

:math:`A` is the area, :math:`I` the second moment about any axis through the
centre, :math:`J` the torsion constant of the closed wall, :math:`c` the distance
of the extreme fibre (a corner), :math:`w` the flat width between the bends and
:math:`r_b` the inside bend radius (``pole_bend_radius``, at most :math:`4t`). A
round tube has :math:`n_s\beta \to \pi` and :math:`c = D_o/2`. These expressions give the
coefficients of ASCE/SEI 48-19 Appendix B to within 0.4 %. A round member uses the
frame's circular section, whose second moment is that of the full annulus,
:math:`(t/D)^2` above the mid-line value.

**Permitted stresses.** ASCE/SEI 48-19 Section 5.2 limits the compressive
stress on the wall, :math:`F_a`, by the wall's slenderness. For a polygon, with
:math:`\lambda = (w/t)\sqrt{F_y/E}`:

.. math::

   F_a = \begin{cases} F_y, & \lambda \le \lambda_1, \\ c_1 F_y\,(1 - c_2 \lambda), & \lambda_1 < \lambda \le \lambda_2 , \end{cases}

=====================================  =================  =================  ===========  ===========  ==================
Section                                :math:`\lambda_1`  :math:`\lambda_2`  :math:`c_1`  :math:`c_2`  Equations
=====================================  =================  =================  ===========  ===========  ==================
8 sides, axial stress up to 6.9 MPa    1.53               2.06               1.42         0.194        (5.2-6), (5.2-7)
8 sides above 6.9 MPa, and 12 sides    1.41               2.20               1.45         0.220        (5.2-8), (5.2-9)
16 sides                               1.26               2.42               1.42         0.233        (5.2-10), (5.2-11)
=====================================  =================  =================  ===========  ===========  ==================

For a round tube, with :math:`F_a` the permitted compressive and :math:`F_b` the
permitted bending stress (eqs 5.2-13 to 5.2-16):

.. math::

   F_a = \begin{cases} F_y, & D_o/t \le 0.131\,E/F_y, \\ 0.75 F_y + 0.0328\,E\,t/D_o, & \text{up to } 0.414\,E/F_y , \end{cases}
   \qquad
   F_b = \begin{cases} F_y, & D_o/t \le 0.207\,E/F_y, \\ 0.70 F_y + 0.0621\,E\,t/D_o, & \text{up to } 0.414\,E/F_y . \end{cases}

:math:`F_y` is the yield strength and :math:`E` Young's modulus (200 GPa at 20 C).
The inputs are refused when a section is beyond :math:`\lambda_2` or
:math:`0.414\,E/F_y` at 20 C (an octagon against 2.06). Between 100 C and about
850 C heating lowers :math:`E` faster than :math:`F_y` (most at 700 C, where
:math:`\lambda` is 1.33 times and :math:`E/F_y` 0.57 times its cold value), which can
carry a section past the limit during a run. The check then continues with the
commentary's elastic stress :math:`3.62\,E/(w/t)^2` for a polygon. For a round
tube it continues with the value at the limit, :math:`0.829\,F_y` for
:math:`F_a` and :math:`0.85\,F_y` for :math:`F_b`, times
:math:`0.414\,(E/F_y)/(D_o/t)`, so that it falls as :math:`E\,t/D_o`. The member is
flagged (``thin`` in ``tower_<tower>_members.csv``). The standard gives no
tested equation in that range. An octagon's :math:`F_a` steps down by up to
:math:`0.06\,F_y` as its axial stress passes 6.9 MPa; that step is the
standard's.

**Checks.** At each end of each beam the frame gives the axial force :math:`P`
(tension positive), the resultant bending moment :math:`M`, the resultant shear
:math:`V` and the torque :math:`T`. The stresses are

.. math::

   f_a = \frac{P}{A}, \qquad f_b = \frac{M c}{I}, \qquad
   \tau_v = V\,\frac{Q}{I\,2t}, \qquad \tau_t = \frac{|T|\,D_o}{2J} ,

with :math:`Q = t D^2 (2 + \beta^2)/4` the first moment of half the wall
(:math:`\tau_v = 2V/A` for a round tube), and :math:`\tau = \tau_v + \tau_t`. The
utilisation is the largest of three ratios, each the standard's combined
stress (eqs 5.2-20 and 5.2-21) over the permitted stress at one point:

.. math::

   u = \max\left[
   \frac{\sqrt{\max(f_b - f_a, 0)^2 + 3\tau^2}}{F_c},\;
   \frac{\sqrt{\max(f_b + f_a, 0)^2 + 3\tau^2}}{F_y},\;
   \frac{\sqrt{f_a^2 + 3\tau^2}}{F_n} \right] .

The first is at the compression fibre, with :math:`F_c = F_a` for a polygon and
:math:`F_b` for a round tube (:math:`F_y` when the axial tension keeps that fibre
out of compression); the second at the tension fibre (eq. 5.2-17); the third at
the neutral axis, with :math:`F_n = F_a` when the member bends or is in
compression and :math:`F_y` in pure tension. A round tube in compression is also
held to :math:`|f_a|/F_a + f_b/F_b \le 1` (eq. 5.2-12). A utilisation of 1 is at
the limit. The strengths are nominal and the loads those computed, without
load factors.

The frame gives :math:`V` and :math:`M` as magnitudes, without the angle between
them. The flexural shear is largest on the neutral axis of the shear, which is
the extreme fibre of the bending when the two are at right angles. Each point
is therefore checked with the full shear. This bounds the standard's check at
every point of the wall for any directions; it is high by at most
:math:`\sqrt{2}`, where :math:`\sqrt{3}\,\tau_v = f_b`, and by about
:math:`D/(2h)` at the base of a shaft of height :math:`h`.

The stresses at a shaft segment's lower end are found on the segment's
mid-height section, which is narrower than the shaft there. Those at its upper
end are found on the shaft's diameter at that end
(``DoTop`` in ``frame_<tower>_members.dat``).

**Why a utilisation and not a force.** A beam has no single strength in
newtons. The capacity record therefore lists a pole member with the capacity
:math:`F_y A` and the demand :math:`u\,F_y A`, so that demand over capacity is the
utilisation.

**Foundation.** The one foundation carries the base shear, the vertical load
(the pole's weight plus the downward part of the loads) and the overturning
moment about the base centre. ``allowable_overturning`` is the capacity of the
component ``<tower>_footing_overturning``.

**Drag.** The shaft is solid to the wind over its diameter: a drag node's width
is :math:`D_o` at its height (across the flats of a polygon; the width across
its corners is 3.5 % larger for 12 sides and 8.2 % for 8) and its coefficient the shape factor of the
cross-section, 1.0 for a round or 12-sided shaft and 1.4 for an 8-sided one
(RUS Bulletin 1724E-204), or ``drag_coefficient``. A 16-sided shaft needs
``drag_coefficient``. The cross-arm carries drag on its two parts outside the
shaft, with its tube's diameter and the factor 1.0. The lattice's
``diagonal_wind_factor`` does not apply.

**Heating.** A tube exchanges heat over its outside perimeter :math:`n_s\beta D_o`
and intercepts the fire over its mean projected width, that perimeter over
:math:`\pi` (:math:`D_o` for a round tube); its area is :math:`A` above. The
section factor is close to :math:`1/t`, so a pole heats more slowly than the angles
of a lattice tower of the same wall thickness, which are exposed on both faces.

**Limits.**

- The analysis is linear. ASCE/SEI 48-19 Section 4.4.1 asks for a geometrically
  nonlinear analysis; the second-order (P-delta) moment is not included. The
  worked example of RUS Bulletin 1724E-205 approximates it as 140 ft-kips beside
  a first-order groundline moment of 1444 ft-kips, about 10 %.
- The pole's buckling as a column is not checked. Its buckling load and the
  missing second-order moment scale with the steel's modulus: a heated pole
  loses stiffness as :math:`k_E` (0.31 at 600 C, 0.13 at 700 C) and can pass
  every stress check while close to that load.
- A stepped shaft with :math:`n` segments has the section at each segment's
  mid-height; the base segment's check uses the moment at the ground on a section
  :math:`(D_b - D_t)/(2n)` narrower than the base. With the default of 10 segments
  the tip deflection and first frequency of a pole tapering from 0.9 m to 0.4 m
  are within 0.5 % of the tapered shaft's; with 5 segments within 2 %.
- A member has one steel temperature. A fire on one side of a wide tube heats
  the facing wall much more than the far one, since conduction round the wall
  takes hours; the model spreads the absorbed heat over the whole wall.
- One cross-arm, at one height, and one shaft: H-frames, several arms, davit
  arms, guys, slip joints and base plates are not modelled.
- A load is tied to the two end joints of the member nearest to it. Its moment
  about the line of those joints (a load off the shaft's and the cross-arm's
  axes, such as another line's attachment) goes to the same joints as a
  moment, so the frame carries the whole load; the stresses inside that member
  between the joints and the load's point are not resolved.
- The reduction of strength with temperature is that of the steel's yield
  strength and modulus (EN 1993-1-2 Table 3.1). ASCE/SEI 48-19 has no rule for
  heated steel.

**Restart.** A checkpoint holds the frame's motion, not the pole's inputs. A
restart must keep ``structure`` and the pole's diameters, wall, sides, bend
radius, arm tube and segments.

**Sources.** ASCE/SEI 48-19, *Design of Steel Transmission Pole Structures*,
American Society of Civil Engineers, 2020, ISBN 978-0-7844-1507-8 (Section 5.2,
its commentary and Appendix B). RUS Bulletin 1724E-204, *Guide Specifications
for Steel Single Pole and H-Frame Structures*, and RUS Bulletin 1724E-205,
*Design Guide: Embedment Depths for Concrete and Steel Poles*, U.S. Department of
Agriculture, Rural Utilities Service (the shape factors and the worked example).
With thanks to ASCE and to the Rural Utilities Service.

Concrete poles
--------------

This section describes how the model stands a prestressed concrete pole on the
frame model, checks its members and heats them in a fire. A tower type with
``conductors.<type>.structure = concrete_pole`` is a hollow round concrete shaft
with prestressing strands in its wall and a round steel tube as its cross-arm, on
one foundation. The implementation is
``Structures/Towers/ERF_ConcreteChecks.{H,cpp}`` (sections and checks),
``ERF_ConcretePoleFrame.{H,cpp}`` (the generated frame) and
``Structures/Conductors/ERF_ConcreteHeat.{H,cpp}`` (class ``ConcreteHeat``, the
walls' temperatures). Without a concrete pole type nothing changes.

**Frame.** The outside diameter tapers linearly from ``base_width`` at the ground
to ``top_width`` at the cross-arm, and the wall from the first value of
``concrete_wall`` to its second. Above the cross-arm the shaft keeps its top section
over ``peak``. It is stepped as a steel pole's: ``segments`` beam elements, each
with the hollow section at its mid-height and a property set of its own. The
members have the modulus ``concrete_modulus`` and the density ``concrete_density``
and are uncracked. The foundation, the links of the loads to the frame and the drag
nodes are those of a steel pole; the shaft is a round surface with the coefficient
1.0 (or ``drag_coefficient``).

**Ultimate moment.** The strength is the one of the PCI guide (ASCE-PCI 1997,
Section 5.5). At failure the strain at the compression face is
:math:`\varepsilon_c = 0.003` and plane sections stay plane. With the neutral axis
at the depth :math:`c` from that face, the concrete carries
:math:`0.85 f'_c` over the depth :math:`\beta_1 c`, and a strand at the height
:math:`y_i` from the axis, in a section of outside radius :math:`R`, has the strain
and the stress

.. math::

   \varepsilon_i = \varepsilon_{pe} + \varepsilon_{ce}
      + \varepsilon_c \frac{(R - y_i) - c}{c} , \qquad
   f_i = \max\!\left(-0.9 f_{pu}, \min(0.9 f_{pu}, E_s \varepsilon_i)\right) .

:math:`\varepsilon_{pe} = f_{pe}/E_s` is the strain of the effective prestress
:math:`f_{pe}` (``strand_prestress``), :math:`\varepsilon_{ce} = n_s A_s f_{pe} /
(A_c E_c)` the concrete's strain under it, :math:`n_s` and :math:`A_s` the number
and the area of the strands, :math:`A_c` the section's area, :math:`E_c` the
concrete's modulus, :math:`f_{pu}` the strands' breaking stress and :math:`E_s =
197.2` GPa (28,600 ksi) their modulus. :math:`\beta_1` is 0.85 up to 4000 psi, less
0.05 for each 1000 psi above and at least 0.65. The depth :math:`c` balances the axial
forces,

.. math::

   0.85 f'_c \int_{A(\beta_1 c)} dA = \sum_i A_s f_i , \qquad
   M_n = 0.85 f'_c \int_{A(\beta_1 c)} y\, dA - \sum_i A_s f_i y_i ,

where :math:`A(\beta_1 c)` is the part of the wall within :math:`\beta_1 c` of the
compression face. The moment is found with a strand on the bending axis and with the
axis between two strands, and the smaller is kept.

**Why the strands stop at 0.9 of their strength.** The guide takes the strands'
stress from a measured curve. The model uses a straight line up to
:math:`0.9 f_{pu}`, the least load at 1 % extension that the guide's strand table
asks for, and holds that stress beyond it. On the twelve sections of the guide's Example 1 the
ultimate moments, times the guide's reduction factor of 0.90, are 1.00 to 1.08 times
the printed ones (1.04 on average).

**Check.** A shaft member is checked at its two ends on the sections there,

.. math::

   u = \frac{\sqrt{M_x^2 + M_y^2}}{M_n} + \frac{|P|}{P_n} ,

with :math:`P_n = 0.9 f_{pu} n_s A_s` in tension and, in compression, :math:`0.85
f'_c A_c` less the pull the strands keep at the strain 0.003. The straight line between
the two strengths is an assumption of this model. It is on the safe side for a cold pole,
whose bending strength a small compression raises. For a heavily heated section it can be on the
other side, by 1.5 % with an axial force of :math:`0.02 P_n` and 11 % with :math:`0.1 P_n` at worst in a
sweep of sections. A utilisation of 1 is the nominal
strength under the loads computed: neither the guide's reduction factor nor load
factors are applied. ``thin`` marks a member whose moment is over its cracking moment

.. math::

   M_{cr} = \left( 7.5 \sqrt{f'_c} + \frac{n_s A_s f_{pe}}{A_c} \right) \frac{I}{R}

(:math:`f'_c` in psi in the square root), from which on the real pole is softer than
the uncracked frame. The cross-arm is checked by ASCE/SEI 48-19, as a steel pole's.

**Heating.** With ``conductors.thermal.towers = true`` every shaft member has a
temperature profile :math:`T(r)` through its wall, at its mid-height section:

.. math::

   C(T) \frac{\partial T}{\partial t} = \frac{1}{r} \frac{\partial}{\partial r}
      \left( k(T)\, r \frac{\partial T}{\partial r} \right) , \qquad
   k \frac{\partial T}{\partial r}\Big|_{R} = \epsilon E + h (T_a - T)
      + \epsilon \sigma (T_s^4 - T^4) , \qquad
   \frac{\partial T}{\partial r}\Big|_{R - t} = 0 .

:math:`E` is the fire's irradiance on the member (the three-point Gauss mean of the
point-source sum, as for the towers' steel), :math:`\epsilon` is
``concrete_emissivity``, :math:`h` ``conductors.thermal.tower_convection``,
:math:`T_a` the air's temperature at the member, :math:`T_s` that of the surroundings
(``conductors.thermal.surroundings_rate``; absolute temperatures in the radiation),
:math:`\sigma` the Stefan-Boltzmann constant and :math:`t` the wall. The
properties are those of concrete in NIST Technical Note 1681, Section 4.6 (after Lie
1992), which the note's Section 4.2.2.1 lets stand for high-strength concrete, with
:math:`T` in °C:

====================  ==================================  ==============
:math:`T` (°C)        :math:`C` (MJ/(m³ K))               :math:`k` (W/(m K))
====================  ==================================  ==============
0 to 200              :math:`0.005\,T + 1.7`              :math:`1.9 - 0.00085\,T` up to 800, 1.22 above
200 to 400            2.7
400 to 500            :math:`0.013\,T - 2.5`
500 to 600            :math:`10.5 - 0.013\,T`
over 600              2.7
====================  ==================================  ==============

The wall is split into ``concrete_cells`` rings. A step is implicit (backward Euler), and
conserves the heat content :math:`\int C\,dT`. A step longer than 2 s is split, since the spalling
is looked for at the end of each: tested once in 30 s, it would come late and the strands 60 °C cooler.
Use at least the default 40 rings with spalling. The cross-arm heats as the steel towers'
members do (:doc:`Conductors`, "Tower steel temperature under a fire"): its
strength follows its temperature, its stiffness in the frame does not.

**Strength left.** Every ring keeps the highest temperature it has had, and so do
the strands. The concrete does not recover its strength on cooling; the strands do in part. In the moment above :math:`f'_c` is multiplied in each ring by TN
1681's factor for high-strength concrete in compression (its Figure 4.13),

.. math::

   \frac{f'_{c,T}}{f'_c} = \begin{cases} 1 & T \le 50 \\ 1.28 - 0.0056\,T & 50 < T \le 100 \\
      0.72 & 100 < T \le 350 \\ 1.31 - 0.00168\,T & 350 < T \le 778 \\ 0 & T > 778 , \end{cases}

and :math:`f_{pu}` by the lower of two factors,

.. math::

   k_s = \min\left( k_{hot}(T),\; k_{res}(T_{max}) \right), \qquad
   k_{res}(T_{max}) = 0.25 + \frac{0.75}{1 + (T_{max}/550)^{6.5}} ,

with the strands' temperature now :math:`T` and their highest :math:`T_{max}` (°C). :math:`k_{hot}` is the
strength of cold-drawn prestressing steel while hot, read from TN 1681's Figure 4.15 (after ACI 216.1-07) to
about 0.01:

======================  ====  =====  =====  =====  =====  =====  =====  =====  =====  =====  =====  =====  =====
:math:`T` (°F)          200   300    400    500    600    700    800    900    1000   1100   1200   1300   1400
:math:`T` (°C)          93    149    204    260    316    371    427    482    538    593    649    704    760
factor                  1     0.983  0.94   0.865  0.76   0.64   0.50   0.375  0.273  0.185  0.116  0.069  0.036
======================  ====  =====  =====  =====  =====  =====  =====  =====  =====  =====  =====  =====  =====

Both factors are 1 up to 93 °C. :math:`k_{res}` is the strength after cooling that MacLean (2007) fitted to
his tests on wires of low-relaxation strand and to earlier data, as Myers and Bailey (2009) give it in their Eq. 1. Against the mean losses of
their own tests on 9.5 and 12.7 mm Grade 270 strand, held hot for an hour:

========================  =====  =====  =====  =====  =====
:math:`T_{max}` (°C)      260    427    538    649    704
measured after cooling    0.977  0.881  0.666  0.406  0.358
:math:`k_{res}`           0.994  0.879  0.652  0.441  0.375
:math:`k_{hot}`           0.865  0.50   0.273  0.116  0.069
========================  =====  =====  =====  =====  =====

**Why two factors.** A pole that holds its line under the fire needs the hot strength. One that is loaded after the
fire has the residual strength. At its highest temperature a strand has the lower, hot one, so its strength
falls as the pole heats and rises in part as it cools.

**Prestress left.** A strand that yields under its prestress while hot keeps only the stress it can hold then, and
cooling does not bring the rest back. In :math:`\varepsilon_{pe}` and :math:`\varepsilon_{ce}` the prestress is therefore

.. math::

   f_{pe,T} = \min\left( f_{pe},\; 0.9\, k_{hot}(T_{max})\, f_{pu} \right) .

For a prestress of 640 MPa in Grade 270 strand this matters from about 480 °C. With the whole prestress kept, the recovered
strands of a slim pole would crush its weakened concrete as it cools.

**Spalling.** When the outer face of a member first reaches ``spall_temperature``,
the outer ``spall_depth`` of its wall falls off, all around and once. The concrete
there carries nothing, the face under it takes the fire, strands that are no longer covered
take the face's temperature, and the frame is rebuilt with the smaller section, as
for a charred wood pole; the member keeps its mass. With
``spall_depth = 0``, the default, nothing spalls.

**Why spalling is an input.** It controls the strength left. In a 400 mm pole with an
80 mm wall and strands 25 mm deep, 100 kW/m² for two minutes takes the covered
strands to 89 °C (with :math:`h = 35` W/(m² K)), where they keep their strength; bared, they follow the face to several
hundred degrees. The sources do not predict when a pole spalls. TN 1681 reports explosive spalling of high-strength
concrete between 220 and 280 °C, measured at the depth that spalls, and depths of 25 to 75 mm.
``spall_temperature`` is the temperature of the outer face, which gets there much sooner: under
100 kW/m² the face of that pole reaches 250 °C in 30 s and the depth of 25 mm in 12 min. The source's range
used for the face therefore gives an early spalling, and a higher value a later one. In the burn tests of
Fouad et al. (2022) on 45 ft prestressed poles with the lower 12 ft in flames, the
concrete spalled 1 to 6 ft above the ground; the pole burned for two minutes failed at
the load of the unburned one (4203 against 4164 lb) and the one burned for three
minutes at 3203 lb, 23 % less. The paper gives neither the walls nor the strands nor any
temperature in the concrete, so the model is not calibrated to it. A separate Python calculation with the
same equations and an assumed section (64 mm wall, strands 25 mm deep) leaves 0.86 of the strength
after two minutes and 0.84 after three without spalling, and 0.70 and 0.68 with 13 mm spalled, where the tests
have 1.01 and 0.77. A user who assesses a
line should run with and without spalling.

**Outputs.** ``concrete_heat.dat`` has one row per concrete pole and output step: the
hottest outer face (°C), the strands' highest peak temperature (°C) and its member, the largest
irradiance (W/m²), the number of members spalled, the least fraction of an
ultimate moment left at the time, the hottest cross-arm member (°C) and the frame's rebuilds.
``tower_<tower>_member_concrete.dat`` has every shaft member's strand peak temperature
and the fraction of its ultimate moment it has at the time, which can rise as the strands cool. ``frame_<tower>_members.dat`` lists each
member's sections and cold strengths. In the capacity record a shaft member has the
capacity :math:`0.9 f_{pu} n_s A_s` with the factor :math:`k_s` of the time and the demand
:math:`u` times that.

**Limits.**

- The irradiance of the side that faces the fire is taken all around the shaft. For a fire on one side
  this overstates the loss of strength.
- The strands of the tests behind :math:`k_{res}` were not under stress while heated, and were held hot for an hour or more.
  Held for 35 minutes they lost less from 538 °C, so a short fire leaves more than computed. Above 704 °C the
  formula is beyond those tests.
- Strands heated past about 430 to 540 °C break without yielding. The ultimate moment here lets every strand keep its
  largest stress while others reach theirs, so it is on the high side for such a pole.
- The concrete's factor is a hot one. Phan and Carino (2001) measured 0.80, 0.81, 0.74 and 0.50 after
  cooling from 100, 200, 300 and 450 °C, where the model takes 0.72, 0.72, 0.72 and 0.55.
- Spalling happens once per member, at once and to one depth.
- The heat that evaporating water takes up is left out, so the wall is somewhat hotter than a moist one.
- A longer fire can leave a stronger pole after cooling. Up to the temperature at which the strands yield, the model keeps
  the whole prestress, which uses up part of the weakened concrete's strength. A longer fire relieves it, and the
  strands recover in part. Slim or highly prestressed sections show this, most of all once spalled. Example: the PCI
  guide's pole at the cross-arm (284 mm outside diameter, 64 mm wall), 100 kW/m², 25 mm spalled at 250 °C and
  :math:`h = 25` W/(m² K). After two hours of cooling 0.34 of the cold moment is left from a 5-minute fire (strands up
  to 395 °C) and 0.47 from a 15-minute one (590 °C).
- The least strength during a fire and its cooling shows this less, but it can still be lower for the shorter fire: under
  200 kW/m² the same section falls to 0.32 in a 2-minute fire and to 0.36 in a 4-minute one. To assess a pole, run a
  range of fire durations with the cooling included, and take the smallest ``moment_left_min`` over all rows of
  ``concrete_heat.dat``. Each row has the least of the pole's members at that time only.
- Thermal strains, the loss of prestress by heating other than by yielding, and the loss of bond between strand and
  concrete are not modelled.
- The frame stays uncracked and its stiffness does not fall with temperature, only with
  spalling. A member flagged ``thin`` deflects more than computed.
- The strands keep their cold modulus when hot. With the reduced one of TN 1681's Figure 4.16 the moment left
  of a spalled section changes by -4 % to +10 %.
- All strands run the whole length. Strands that stop part of the way up, as in some
  tall poles, are not modelled, nor the development length near the top, spiral
  reinforcement, shear or torsion.
- The analysis is linear, as for a steel pole: no second-order moment.
- The air temperature comes from the flow; a flame that touches the pole is represented only
  by the irradiance.

**Restart.** A checkpoint holds the walls' temperatures and peaks, the spalled members and the
cross-arm's temperatures (``<chk>/conductors/concrete_heat``) and, with the
frame's motion, the depths its sections lost. A restart must keep ``structure``,
the dimensions, ``strand_depth``, ``concrete_cells`` and ``spall_depth``. The other strand keys,
``concrete_strength``, ``concrete_emissivity`` and ``spall_temperature`` are not in the checkpoint:
the restart uses the inputs' values. A restart with
``conductors.thermal.towers = false`` from a checkpoint with a spalled member stops; from one
without, it carries on at the cold strength, with a warning. A restart also stops when the walls and the frame in the
checkpoint do not have the same members spalled.

**Sources.** ASCE-PCI Committee on Concrete Poles (1997), Guide for the Design of
Prestressed Concrete Poles, *PCI Journal* 42(6), 94-134 (Section 5.5, Appendix G).
Phan, L. T., McAllister, T. P., Gross, J. L. and Hurley, M. J., editors (2010), *Best
Practice Guidelines for Structural Fire Resistance Design of Concrete and Steel
Buildings*, NIST Technical Note 1681 (Sections 4.2, 4.4.5 and 4.6). Phan, L. T. and Carino, N.
J. (2001), *Mechanical Properties of High-Strength Concrete at Elevated Temperatures*,
NISTIR 6726. Myers, J. J. and Bailey, W. L. (2009), Residual properties of seven-wire low relaxation
prestressing tendon subjected to extreme temperatures, *PCI/NBC*. MacLean, K. (2007), *Post-fire assessment of
unbonded post-tensioned concrete slabs*, MSc thesis, Queen's University (as cited there). Fouad, F. H., Ackerman, M. and Barnett, R. (2022), Fire testing of
concrete and steel electric utility poles, *Electrical Transmission and Substation
Structures 2022*, 596-608, doi:10.1061/9780784484463.048. RUS Bulletins 1724E-206 and
1724E-216, U.S. Department of Agriculture, Rural Utilities Service (usual strengths, covers
and walls). With thanks to PCI, NIST, ASCE, the Rural Utilities Service and these authors.

Wood poles
----------

This section describes how the model stands a wood pole on the frame model,
checks its members and removes the section a fire chars. A tower type with
``conductors.<type>.structure = wood_pole`` is a solid round wood shaft with a
rectangular timber cross-arm on one foundation. The implementation is
``Structures/Towers/ERF_WoodChecks.{H,cpp}`` (sections and checks),
``ERF_WoodPoleFrame.{H,cpp}`` (the generated frame) and
``Structures/Conductors/ERF_WoodChar.{H,cpp}`` (class ``WoodChar``, the char
depths). Without a wood pole type nothing changes.

**Frame.** The shaft tapers linearly from ``base_width`` at the ground to
``top_width`` at the cross-arm and keeps the top diameter over ``peak``. It is
stepped as a steel pole's: ``segments`` beam elements, each with the solid round
section at its mid-height. The cross-arm is one timber, ``arm_timber`` wide (along
the line) and deep (vertical), ``arm_length`` from tip to tip. Every member has
its own property set, so that a fire can reduce each alone. The wood has the
modulus :math:`E` (``wood_modulus``), the shear modulus :math:`G`
(``wood_shear_modulus``, or :math:`E/16`) and the density ``wood_density``. The
foundation, the links of the loads to the frame and the drag nodes are those of
a steel pole.

**Strength.** RUS Bulletin 1724E-200 gives a pole's ultimate moment capacity at
a section as

.. math::

   M_A = F_b\, S , \qquad S = \frac{\pi d^3}{32} ,

(the definition under its Eq. 13-1, and its Eqs. 13-13 and 13-14) with :math:`F_b` the designated bending strength of the species
(the modulus of rupture, its Table 13-1; ``wood_strength``) and :math:`d` the
diameter at the section. The model's utilisation of a round member is the
largest normal stress over that strength,

.. math::

   u = \frac{1}{F_b}\left( \frac{\sqrt{M_x^2 + M_y^2}}{S} + \frac{|P|}{A} \right) ,
   \qquad A = \frac{\pi d^2}{4} ,

and of the rectangular cross-arm, of width :math:`b` and depth :math:`h`,

.. math::

   u = \frac{1}{F_b}\left( \frac{6\,|M_x|}{b\,h^2} + \frac{6\,|M_y|}{h\,b^2}
       + \frac{|P|}{b\,h} \right) ,

with :math:`M_x` the moment that bends the depth (vertical loads), :math:`M_y` the
one that bends the width (loads along the line), :math:`P` the axial force and
:math:`F_b` the arm's strength (``arm_strength``, or the shaft's). A tapered
segment is checked at its two ends on the diameters there, so the governing
section of a tapered pole can lie above the ground (the bulletin checks a pole
of 55 ft or less at the groundline only).

A utilisation of 1 is the modulus of rupture under the loads computed. It is
not the bulletin's design limit. The bulletin's Eq. 13-1 asks that
:math:`\phi M_A` be at least the sum of the moments multiplied by load factors,
with the strength factor :math:`\phi` of its Tables 11-6 and 11-7 (RUS values):
0.65 for wood poles and 0.50 for crossarms under the NESC district loads, 0.75
and 0.65 under extreme wind. The model applies neither factor. A user who
wants the design check compares :math:`u` with :math:`\phi` and factors the
loads.

**Why the axial term.** The bulletin's check is the moment alone; it carries the
vertical load as a second-order moment, which this linear frame does not
have. The axial stress against the same strength is an assumption of this
model. In the test case it is 4 % of the bending stress at the start and 2 % at
the end.

**Charring.** With ``conductors.thermal.towers = true`` every member of a wood
pole has a char depth :math:`d_{char}` and an exposure time :math:`t_{exp}`. Both
grow while the fire's irradiance :math:`E` on the member (the three-point Gauss
mean of the point-source sum, as for the towers' steel) is at least the onset
flux :math:`E_{on}`:

.. math::

   \frac{d\, d_{char}}{dt} = \beta_0 , \quad \frac{d\, t_{exp}}{dt} = 1
   \qquad \text{while } E \ge E_{on} ; \quad \text{otherwise both stay.}

:math:`\beta_0` is ``char_rate`` and :math:`E_{on}` is ``char_onset_flux``. A char
depth never recovers.

**Section left.** The checks follow the reduced cross-section method of EN
1995-1-2 (2004; König 2005): the section loses, on every face, the depth

.. math::

   d_{ef} = k_n\, d_{char} + d_0 \min\!\left(1, \frac{t_{exp}}{t_0}\right) ,

where :math:`k_n = 1` for the round shaft and 1.23 for the rectangular arm (the
notional depth that stands for the rounding of its corners), :math:`d_0` is the
zero-strength layer of heated wood under the char (``zero_strength_layer``) and
:math:`t_0` the time over which it builds up (``zero_strength_time``; 0: at once).
The defaults are that standard's 7 mm built up over 20 min.
A round member keeps :math:`d - 2 d_{ef}` and the arm :math:`b - 2 d_{ef}` by
:math:`h - 2 d_{ef}`. The utilisation above is found on the section left, with the
same :math:`F_b`. As an example, the 371 mm groundline of the bulletin's 55 ft
class 1 pole keeps 318 mm after 30 min at 0.65 mm/min with a 7 mm layer, and
0.63 of its section modulus.

The frame is rebuilt on the sections left, no dimension below a quarter of its
first value, when :math:`|1 - (x/x_f)^4|` of a member exceeds the fraction
``conductors.thermal.tower_reduction_tolerance``, with :math:`x` its narrowest
dimension left now and :math:`x_f` the one the frame was built on (the change of
a round member's bending stiffness, and a bound on that of the arm's, whose
two dimensions are both tested). Each member keeps its mass. A rebuild keeps
the motion about the equilibrium under the last step's loads and moves the
structure by the change of its static deflection. On one pole, which is
statically determinate, the member forces under those loads are the same
before and after it; in an H-frame they move with the members' stiffnesses.
The
damping coefficients are set again from the new first frequency, so
``damping_ratio`` holds for the charred pole. The checks use the present depths
at every step.

**Why the rate is an input.** EN 1995-1-2 and the papers cited below give no
rule for the char rate under a wildfire. The default, 0.65 mm/min, is the
one-dimensional rate of softwood under the standard fire of EN 1995-1-2 (König
2005). Schmid and Frangi (2021) list measured rates from 0 to 2.3 mm/min for
external heat fluxes of 5 to 120 kW/m² and gas speeds of 1 to 6 m/s, and report
that the rate follows the heat flux alone poorly. Machado et al. (2025)
measured char depths up to 8 mm on protected pine poles at incident fluxes up
to 20 kW/m². The user therefore gives the rate and the onset flux for the case.

**Flags.** ``thin`` in a member's check marks a member whose whole section is
narrower than the least width for which the one-dimensional rate holds,
:math:`2 d_{char} + 80` mm for :math:`d_{char} \ge 13` mm and
:math:`8.15\, d_{char}` below (König 2005, Eq. 5). The 92 mm arm of the test
pole is thin from a char depth of 11.3 mm.
A member whose section would vanish keeps 1 % of its dimensions in the checks,
so that its utilisation stays finite, and is counted as charred through.

**Capacity record.** As for a steel pole, a wood member has the capacity
:math:`F_b A` on the area left and the demand :math:`u\,F_b A`.

**Drag.** The shaft is a round surface with the coefficient 1.0 on its diameter
(or ``drag_coefficient``). The cross-arm carries drag on its depth outside the
shaft with the coefficient 1.5625, the ratio of the bulletin's wind pressure on
flat surfaces to that on round ones (0.004 over 0.00256). Charring does not
change the drag.

**Outputs.** ``wood_char.dat`` has one row per wood pole and output step: the
largest char depth (m), its member, the longest exposure (s), the largest
member irradiance (W/m²), the least fraction left of a member's narrowest
dimension, the frame's rebuilds so far, the number of members charred through
and the number that are thin. ``tower_<tower>_member_char.dat`` has every member's char depth.
``frame_<tower>_members.dat`` lists each member's strength, diameters or width
and depth, and for an H-frame's brace its unbraced length and its hardware's
capacity.

**Limits.**

- The char rate is constant while the irradiance is over the onset flux. It
  does not vary with the flux, the wind, the moisture or the species, and
  flaming of the pole itself after the fire front has passed is not modelled.
  The default rate is at the low end of the rates measured in moving air
  (Schmid and Frangi 2021), so it can under-predict the char of a wind-driven
  fire; charring that goes on after the front under-predicts it too.
- A member chars on the mean irradiance over its length. A long segment whose
  lower part alone is over the onset flux can stay uncharred; more ``segments``
  resolve this.
- A charred member keeps its mass, although char is lighter than wood. This
  keeps the vertical load and slightly raises the axial stress.
- Every face of a member chars alike. A fire on one side chars that side more;
  taking the whole perimeter is the conservative choice for the section left.
- The one-dimensional rate is used on the round shaft. The sources used here
  give no notional rate for round sections. The radial rate of a round section
  rises as its core shrinks, so this choice can under-predict the loss; the
  effect is small while the char depth is a small part of the radius.
- The zero-strength layer and the rate come from tests under the standard
  fire. A wildfire's exposure is shorter and can be more intense.
- Preservative treatment, checks (drying cracks), decay and knots are not
  modelled. The bulletin's strength is that of a new pole.
- The analysis is linear, as for a steel pole: no second-order moment and no
  column buckling check. A charred pole loses stiffness as the fourth power of
  the diameter left.
- One shaft and one cross-arm: guys and several arms are not modelled. Two
  poles under one cross-arm are their own structure (`Wood H-frames`_).
- The cross-arm's bolts and braces and the insulator's fittings are not
  checked, and the full section is used: the bulletin's moment reduction for
  bolt holes is not applied.
- The frame is rebuilt in steps, and the line attachments move by the change
  of the static deflection at each one (millimetres in the test case). The
  line's tension follows in steps: 0.8 % of the tension at each rebuild in the
  test case, with no peak above the last value. These numbers are from the
  test builds, which use the bundled MoorDyn stub; they have not been checked
  with MoorDyn-C. The tension at the end is the
  same to six digits with the tolerance 0.005 (49 rebuilds) and 0.02 (14), and
  1.8 % lower with 0.08 (3 rebuilds).
- With ``zero_strength_time = 0`` the whole layer is lost in the first
  charring step: for a 10 mm layer a stiffness step of 15 to 44 % for
  diameters of 0.5 to 0.15 m. The default builds the layer up over 1200 s.

**Restart.** A checkpoint holds the char depths, the exposure times and the
rebuild counts (``<chk>/conductors/wood_char``) and, with the frame's motion,
the depths its sections were built on. A restart must keep ``structure`` and
the pole's dimensions and segments; a wood pole does not take a steel pole's
saved state. A restart with
``conductors.thermal.towers = false`` from a checkpoint whose frame was rebuilt
on charred sections stops; from one whose pole had charred less than the
rebuild tolerance it carries on without the char, with a warning.

**Sources.** RUS Bulletin 1724E-200, *Design Manual for High Voltage
Transmission Lines*, U.S. Department of Agriculture, Rural Utilities Service,
2015 (Eq. 13-1, Tables 13-1 and 13-2, Appendix F). König, J. (2005),
Structural fire design according to Eurocode 5: design rules and their
background, *Fire and Materials* 29, 147-163, doi:10.1002/fam.873. Frangi, A.,
Just, A., Hakkarainen, J., Schmid, J. and Werther, N. (2023), Eurocode 5
revision: fire design of timber structures, INTER meeting 56, paper 56-16-01,
doi:10.3929/ethz-b-000649537 (a zero-strength layer constant in time, 14 mm as
the general value for linear members and 10 mm where bending or tension
governs; ``zero_strength_layer = 0.010`` with ``zero_strength_time = 0`` gives
that rule). Schmid, J. and Frangi, A. (2021),
Structural timber in compartment fires: the timber charring and heat storage
model, *Open Engineering* 11, 435-452, doi:10.1515/eng-2021-0043. Machado, J.
S., Cordeiro, E., Knapic, S., Morgado, T. and Dias, A. M. P. G. (2025), Fire
protection of utility pine wood poles, *Fire* 8(1), 3, doi:10.3390/fire8010003.
With thanks to the Rural Utilities Service and to these authors.

Wood H-frames
-------------

This section describes how the model stands two wood poles under one cross-arm
on the frame model. A tower type with
``conductors.<type>.structure = wood_h_frame`` is two of the wood poles of the
section above, ``pole_spacing`` apart across the line, each on its own
foundation, with one timber cross-arm and, when ``x_brace`` is given, an
X-brace between them. The members' checks, the charring and the outputs are
those of a wood pole. The implementation is
``Structures/Towers/ERF_WoodHFrame.{H,cpp}`` (the generated frame) and the
brace's column check in ``ERF_WoodChecks.{H,cpp}``. Without an H-frame type
nothing changes.

**Frame.** The poles stand at :math:`y = \pm s/2` from the tower's position,
with :math:`s` the spacing and :math:`y` across the line. Each is stepped as a
single wood pole, and is cut also where the X-brace meets it. The cross-arm is
one timber, ``arm_length`` from tip to tip. It lies beside the poles, as a
bolted cross-arm does, at the distance

.. math::

   e = \tfrac{1}{2}\,( d_{top} + b )

along the line from the poles' axes, with :math:`d_{top}` the poles' diameter
at the cross-arm and :math:`b` the timber's width. The lines hang from the
cross-arm, so their vertical pull has the lever :math:`e` about the poles'
axes. The cross-arm has a joint at each line that hangs between the poles, so
that its largest bending moment, under the load, is found; a line within 5 cm of a pole, of the
centre or of another line adds none.

Both poles start from the ground at the tower's centre. On a slope across
the line the uphill pole's lowest drag nodes can lie below the terrain; they take
the wind at its surface.

**Bolts.** A short member along the line joins each pole's top to the
cross-arm. It has the area and the bending stiffness of the pole's top section
and the torsion constant :math:`10^{-8}` times that section's, no mass and no
weight. The cross-arm can therefore turn about the bolt's axis: no moment in
the poles' plane passes between a pole and the cross-arm, while forces and the
other moments do. This is the bulletin's assumption for an H-frame without
knee braces, a point of zero moment at the cross-arm (RUS Bulletin 1724E-200,
the H-frame analysis with its Figure 13-12). A bolt is not checked and does
not char.

**X-brace.** Two timbers cross between the poles, from the foot joint on one
pole (the first value of ``x_brace``, a height above the base) to the head
joint on the other (the second). The frame has four members, from the four
joints to the crossing point, with rigid ends. Each has the section
``brace_timber``: the width :math:`b_x` along the line and the depth
:math:`h_x` in the poles' plane. A brace is checked as the cross-arm is, on
its bending and axial stress against ``arm_strength``, and in compression as
a column by the bulletin's Eq. 13-17 (the one for crossbraces, on its page
13-30):

.. math::

   P_{cr} = \frac{A\,\pi^2 E}{(k\ell / r)^2} , \qquad
   k\ell = \frac{L_d}{2}\,\frac{s - d_m}{s} , \qquad
   r = \frac{\min(b_x, h_x)}{\sqrt{12}} ,

with :math:`A = b_x h_x`, :math:`L_d = \sqrt{s^2 + (z_h - z_f)^2}` the
diagonal between the poles' axes, :math:`z_f` and :math:`z_h` the heights of
the foot and the head, and :math:`d_m` the poles' diameter at the brace's
mid-height. :math:`k\ell` is half the diagonal between the poles' faces. For a
brace at 45 degrees it is the length of the bulletin's Table 13-3, half of the
poles' spacing less the pole's diameter, over 0.707. The brace's axial
capacities are

.. math::

   P_c = \min\left( F_b A ,\; P_{cr} ,\; P_h \right) , \qquad
   P_t = \min\left( F_b A ,\; P_h \right) ,

with :math:`P_h` the load the brace's hardware holds (``brace_capacity``; the
default 88964 N is the 20,000 lb the bulletin recommends as the ultimate load
of a crossbrace; 0: not applied). The brace's ends are rigid, so it also
bends. Its utilisation is the linear sum

.. math::

   u = \frac{|P|}{P_c \text{ or } P_t}
       + \frac{1}{F_b}\left( \frac{6\,|M_x|}{b_x h_x^2}
       + \frac{6\,|M_y|}{h_x b_x^2} \right) ,

with :math:`P_c` for compression and :math:`P_t` for tension. On a charred
brace :math:`A` and :math:`r` are those of the section left, and
:math:`k\ell` stays. The unit tests reproduce the three rows of Table 13-3
(26,100, 20,200 and 21,600 lb).

**Why a frame and not the bulletin's equations.** The bulletin solves an
H-frame by hand with three assumptions: a point of zero moment on each pole
between its braced points, placed by its Eq. 13-16, and equal shear in the two
poles there. The frame model needs none of them: it solves the two poles, the
cross-arm and the braces together, so the points of zero moment follow from
the members' stiffnesses and move as a fire chars one pole more than the
other. In the unit test of a braced frame under a load across the line, the
poles' axial forces are within 15 % of the hand method's.

**Foundations.** Each pole has its own fixed base. The log gives the larger
compression and the larger uplift of the two (``max_compression``,
``max_uplift``), flagged against ``allowable_compression`` and
``allowable_uplift``. ``allowable_overturning`` is compared with the moment at
the base of each pole, weight included, and the larger of the two is the
demand of the capacity record. The ``overturning`` column of ``towers.dat`` is
the moment of the wind's and the line's loads about the point midway between
the two bases; with an X-brace most of it reaches the ground as a couple of
the poles' vertical loads.

**Drag.** Both shafts carry the drag of a single pole's; one pole does not
shelter the other. The cross-arm carries drag on its depth over its whole
length, and each brace on its depth along its diagonal, both with the flat
coefficient 1.5625 and the wind normal to the member.

**Test case.** ``Conductors_WoodHFrame`` stands two of the bulletin's 55 ft
class 1 poles 3.81 m (12.5 ft) apart under a 7 m cross-arm, with the 115 kV
X-brace of Table 13-3 from 6.0 to 9.81 m: 34 nodes, 36 members, 1851 kg, first
natural frequency 0.96 Hz. In the 25 m/s wind the pole on the lee side carries
12.7 kN and the other 7.3 kN. A script with its own beam model reproduces each
pole's load, the governing utilisation on the whole and on the charred
sections, and the cross-arm's displacement on the rebuilt frame. The coupling
step of 2 s does not resolve the frame's 0.96 Hz, so the response in the case
is quasi-static
(``Tests/test_files/Conductors_WoodHFrame/README.md``).

**Limits.**

- The limits of a wood pole hold, with the linear analysis: the brace's column
  check is the only buckling check, and the poles have none.
- The brace's sum of the axial and the bending ratio has no amplification of
  the moment by the axial force. A beam-column rule with that amplification
  gives a larger value: 0.34 against this sum's 0.32 for the braces of the
  unit test's frame.
- :math:`F_b A` as an axial capacity is an assumption of this model, as the
  axial term of a pole's check is. Wood's strength in compression along the
  grain is below its modulus of rupture. It governs a brace only when
  :math:`k\ell / r` is under about 50 and ``brace_capacity`` is 0 or raised;
  with the default capacity and the braces of Table 13-3 it does not.
- :math:`k\ell` is half the diagonal: the other diagonal, in tension, holds
  the crossing point. A load case with both diagonals in compression is not
  covered.
- A brace's drag is taken on its depth for every wind direction. The wind in
  the poles' plane meets its width, so this part is over-predicted (by 1.9 %
  of the structure's drag across the line in the test case).
- The heights in ``x_brace`` are measured from each tower's base, and the rule
  that a brace's joint lies on a segment's end or 0.05 m from it uses each
  tower's own cross-arm height. On terrain where a type's towers have
  different heights, a brace height that fits one tower can stop the run at
  another; the message names the tower.
- The bolts and the brace's end fittings are not modelled as parts. The bolt
  is a hinge of full strength; the hardware's capacity is the one number
  ``brace_capacity`` on the brace's axial force.
- The brace's ends are rigid, so a brace also carries a small moment. The
  bulletin treats a brace as pinned.
- Knee braces and V-braces, a double cross-arm, a second X-brace and guys are
  not modelled.
- The bases are fixed. The bulletin notes that a base that rotates lowers the
  point of zero moment below the braces and raises the pole's moment at the
  lower brace.
- The test case has no uplift: the uplift check is covered by the unit tests
  alone.
- ``allowable_uplift`` and ``allowable_compression`` are inputs. The bulletin's
  embedment and bearing rules are not applied.

**Restart.** As for a wood pole. The checkpoint records the mass, the
joints and a sum of the members' stiffnesses of every tower that bends as a frame. A restart whose inputs give
another frame stops with a message that names the type: it must keep
``structure`` and the dimensions the frame is made from, among them
``pole_spacing``, ``x_brace`` and ``brace_timber``, the moduli, and the places
where lines hang between the poles. A checkpoint written
before a part of this record is read without that part of the check. An H-frame's
checkpoint from before its cross-arm had joints where the lines hang is another frame's
and cannot be continued.

**Source.** RUS Bulletin 1724E-200 (Eqs. 13-16 and 13-17, Table 13-3,
Figures 13-12 to 13-14), cited above. With thanks to the Rural Utilities
Service.

Steel at temperature
--------------------

This section describes how the steel's temperature softens and weakens the
frame, by EN 1993-1-2 (Eurocode 3, structural fire design) Table 3.1, linear
between its rows:

==================  ==  ===  ===  ===  ====  ====  ====  ====  ======  =====  ======  ====
:math:`\theta` (C)  20  200  300  400  500   600   700   800   900     1000   1100    1200
:math:`k_y`         1   1    1    1    0.78  0.47  0.23  0.11  0.06    0.04   0.02    0
:math:`k_E`         1   0.9  0.8  0.7  0.6   0.31  0.13  0.09  0.0675  0.045  0.0225  0
==================  ==  ===  ===  ===  ====  ====  ====  ====  ======  =====  ======  ====

(both 1 at 100 C and below). A member at :math:`\theta` has :math:`k_E E` and
:math:`k_E G` in its stiffness, and :math:`k_y F_y` and :math:`k_E E` in its checks; its
mass is unchanged, and thermal expansion is not modelled. Temperatures must stay
below 1200 C, where no stiffness is left.

``conductors.<type>.steel_temperature`` sets every member of the type's
frames at one temperature for the run. A frame tower can also be heated member by
member while it moves (``FrameTower::set_temperature()``, the entry point for a
fire model): the frame is rebuilt and re-factored, the tower carries on from the
same position and velocity, and its static equilibrium under the weight, its
support reactions under it, its first natural frequency and its Newmark
factorisation follow the heated frame's stiffness; the Rayleigh coefficients stay those of
the frame at its first temperature.

Outputs
-------

This section lists the files a frame tower's driver writes to its diagnostics
directory from the frame's results (the conductor line model, with its keys
``conductors.diagnostics_dir``, ``node_output_int`` and ``stats_start``;
the frame itself writes nothing).

- ``towers.dat``: for a tower whose members are checked, ``<tower>_utilisation``
  and ``<tower>_member``, the largest utilisation and the member it is in.
- ``tower_<tower>_stats.csv``: ``max_utilisation`` among the quantities.
- ``tower_<tower>_members_stats.csv``: per member, ``m<id>_axial`` (its tension, or
  minus its compression, whichever is larger; N) and ``m<id>_utilisation``, with
  their mean, rms, minimum and maximum since ``stats_start``.
- ``tower_<tower>_members.csv``: per member its role, joints, temperature, length,
  :math:`r`, :math:`L/r`, :math:`KL/r` and its limit, :math:`w/t`, :math:`F_y` and :math:`E` at
  its temperature, :math:`F_a`, its tensile and compressive strengths and the two
  flags. For a pole's member, ``w_t`` is :math:`w/t` of a polygon or :math:`D_o/t` of
  a round tube, the slenderness limit is 0 (none), the strengths are :math:`F_y A`
  and :math:`F_a A`, and ``thin`` marks a section beyond the range of ASCE/SEI
  48-19's equations. For a wood member, the strengths are :math:`F_b A` on the
  section left and ``thin`` marks a section under the least width for the
  one-dimensional char rate. For a concrete member, :math:`F_y` is :math:`f'_c`, the strengths
  are :math:`P_n` in tension and compression with the strengths left at the time and ``thin`` marks a
  moment over the cracking moment.
- ``tower_<tower>_frame.dat``, every ``node_output_int`` steps: the frame nodes'
  displacements (frame axes, from where the frame stands under its weight at its
  first temperature) and the members' utilisations; its header lists the nodes'
  positions and the members' ids.

Reading SubDyn input files
--------------------------

This section lists the part of a SubDyn input file (OpenFAST 5.0 layout) the
reader takes, and what it refuses.

=========================================== ===============================================================
SubDyn section                              Read as
=========================================== ===============================================================
FEA and Craig-Bampton parameters            ``FEMMod`` 1 or 3 (2 and 4 refused), ``NDiv`` :math:`\ge 1`
Structure joints                            id and position; ``JointType`` must be 1 (cantilever)
Base reaction joints                        six flags (1 fixed, 0 free) and an optional SSI file, relative
                                            to the SubDyn file's directory
Interface joints                            one id: the cross-arm's centre, where the lines are tied
Members                                     ``MType`` 1/1c, 1r or 4 with the same property set at both
                                            ends and ``MSpin`` (deg); cables (2), rigid links (3) and
                                            springs (5) are refused
Circular, rectangular, arbitrary properties every row
Cable, rigid link, spring, cosine matrices  skipped
Joint additional concentrated masses        mass, inertia and the centre's offset
=========================================== ===============================================================

``write_subdyn()`` writes a frame back in the same layout, every value to 17
significant digits (and a support spring to an SSI file beside it), so that this
reader and SubDyn read the same frame; it writes no temperatures.

Every check names the file, and the line or the item: an unknown joint, a
property set missing from its member type's table, a zero-length member, a
joint on no member, a non-positive modulus or section value, a support listed
twice, an SSI file on a support with no free degree of freedom.

Verification
------------

This section lists what the unit tests ``DirectionCosines``, ``BeamElement``,
``Frame``, ``BeamMass``, ``FrameModes``, ``FrameDynamics``, ``RigidBodyMass``,
``FrameSubDyn``, ``FrameTower``, ``RigidLink``, ``LatticeFrame``,
``MemberChecks``, ``HeatedFrame``, ``PoleChecks``, ``PoleFrame``, ``PoleTower``,
``ConcreteChecks``, ``ConcretePoleFrame``, ``ConcretePoleTower``, ``ConcreteWall`` and ``ConcreteHeat``
(``Structures/Tests/Unit``) compare with.

- Beam theory, exact for these elements at the nodes, with one and five elements
  per member: a cantilever's tip deflection :math:`PL^3/(3EI)` (plus
  :math:`PL/(\kappa G A)` with shear deformation) in both bending planes, its tip
  rotation, :math:`PL/(EA)` and :math:`TL/(G J_t)`; the sag of a cantilever under its
  own weight, :math:`wL^4/(8EI)` (plus :math:`wL^2/(2\kappa G A)`); a vertical member's
  sink under its weight and a mass, :math:`\rho g L^2/(2E) + m g L/(EA)`.
- A spring base: the tip moves by the beam's bending plus the base's translation
  and tilt from the spring's own coupled solve.
- A fixed portal frame's sway, :math:`P h^2 (2a + 3b)/(12 a (a + 6b))` with
  :math:`a = E I_c/h` and :math:`b = E I_b/W` (slope-deflection).
- A triangulated truss of slender members: the pin-jointed member forces and
  reactions.
- Concrete poles: the ultimate and cracking moments of the twelve sections of Example 1 in
  the PCI guide's Appendix G, within 9 % and 6 %; the ultimate moment of a cold and of a heated, spalled
  section against a strip integration in Python, to 0.02 %; a wall's temperatures over 120 s of
  100 kW/m² and 18 min of cooling against a fine-mesh solution in Python, within 2 °C at the face and
  0.4 °C at the strands; the heat content against the heat taken in; a restart to the bit. The test case
  ``Conductors_ConcretePole`` checks a whole run against a script that shares no code with the model.
- Equilibrium: on a lattice tower with a spring base, the reactions balance
  arbitrary joint loads and gravity in force and in moment.
- SubDyn stiffness: three SubDyn input files (``Structures/Tests/test_files/FrameSubDynTower``,
  cases A and B of a 25 m lattice tower and case T of a 30 m one) read by ERF's
  reader give the stiffness condensed to the tower's interface joint, a 6 x 6
  matrix, that SubDyn writes as ``KBBt`` (OpenFAST 5.0.0, double precision), to
  the 7 digits SubDyn prints. Cases A and T have Euler-Bernoulli arbitrary
  sections; case B Timoshenko circular, rectangular and spun arbitrary sections,
  two elements per member and a base joint on a coupled spring.
- Mass: an element moves :math:`\rho A L` in every translation and :math:`\rho J_0 L` in a
  twist; a concentrated mass's 6 x 6 matrix gives the kinetic energy of the
  offset rigid body for any motion.
- Modes: a cantilever's bending (two modes in each plane), axial and torsional
  frequencies from beam theory; mass orthonormality and the eigenproblem's
  residual; a stiff post on a spring base with masses ringing at the base's own
  coupled frequencies; the Sturm count of modes below a shift.
- SubDyn modes: the 20 lowest natural frequencies of the two cases above and of a
  third with concentrated masses at the cross-arm tips (offset centres and
  products of inertia) and a mass on the spring base equal those SubDyn writes
  as ``Full_frequencies``, to its 7 digits; case B's cluster of eight modes within
  0.25 % of each other included.
- Coupling: a link keeps a force and its moment and does no work; a tower of
  case T (``Structures/Tests/test_files/FrameSubDynTower/caseT``, a 30 m lattice tower with a 12 m cross-arm) turned 30 degrees rings at SubDyn's first frequency
  (4.219267 Hz, 6800.110 kg), settles under steady drag and a line's pull where
  the frame's static solution of the linked loads puts it, and its footings
  carry the applied loads, their moment and the weight, the downwind legs the
  more compressed; a frame whose cross-arm is far from the lines' attachment is
  refused.
- Generated towers: a generated 30 m tower with a peak (case G,
  ``Structures/Tests/test_files/FrameSubDynTower/caseG``, written by ``write_subdyn()`` with
  ``angle_principal_axes = false``) has SubDyn's ``KBBt`` at the cross-arm's
  centre and its 10 lowest natural frequencies, to SubDyn's 7 digits (SubDyn's
  ``MSpin`` sense itself is checked on case B's turned diagonals); every
  generated angle lies on its principal axes as described, on the shaft and on
  the cross-arms; its geometry (corners, taper, crossings,
  tips) and member counts are those described; under a lateral load at the
  cross-arm, the members cut by any horizontal plane balance the load above it,
  the legs carrying more than three quarters of the overturning moment; a written file
  reads back to the same frame.
- Member checks: an angle's properties against the two rectangles by hand and a
  tabulated L100x100x10; the six slenderness curves and their meeting at 120; the
  local-buckling and column curves continuous at their limits; EN 1993-1-2's
  table; tensile and compressive strengths, flags and heated members; a column's
  axial force; the member file's round trip and its refusals. A frame tower's
  checks equal those of the frame's static solution, at rest before its first
  step and settled under steady loads.
- Tubular poles: the section coefficients ASCE/SEI 48-19 prints in Appendix B
  (to 0.4 %); :math:`F_a` and :math:`F_b` at chosen slenderness on every branch of
  Section 5.2, the octagon's change of curve at 6.9 MPa and the range limits; hand
  values of the utilisation in bending, tension, compression, shear and torsion,
  cold and at 500 C; a stepped cantilever's tip deflection, the sum over its
  segments of :math:`\int (L - z)^2/(E I_i)\,dz`; the groundline shear of 16.99 kips
  and moment of 1373 ft-kips of RUS Bulletin 1724E-205 Example 1 from its seven
  wire loads, and its 1.70 kips and 71 ft-kips of wind on the pole at 10 psf; one
  foundation under the whole weight; the refusals of lattice-only keys. The case
  ``Tests/test_files/Conductors_SteelPole`` checks a pole in a run.
- Steel at temperature: a frame at a uniform 600 C moves :math:`1/k_E` as far under
  the same loads and gravity, with the same member forces; a tower heated while
  settled keeps its place, rings at :math:`\sqrt{k_E}` times its frequency and
  settles where the heated frame's static solution puts it; a saved state
  carries the members' temperatures.
- Time response: a cantilever released in its first mode follows
  :math:`\cos(2 n \arctan(\omega h/2))` and keeps its energy to :math:`10^{-11}`; with Rayleigh
  damping the mode follows Newmark's recursion for the damped oscillator of its
  frequency and ratio; a damped tower under a sudden load and gravity settles at
  the static solution; a saved and restored state continues bit for bit.
