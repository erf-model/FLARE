.. role:: cpp(code)
   :language: c++

.. _sec:FireCredits:

Related codes and credits
=========================

FLARE builds on published fire models and on other fire codes. This page lists
them in one place: what FLARE takes from each, and where FLARE's form differs.
The differences are stated so that results can be compared; they are not a
ranking.

Fire codes
----------

.. list-table::
   :header-rows: 1
   :widths: 18 44 38

   * - Code
     - What FLARE takes from it
     - Where FLARE differs
   * - FARSITE (Finney 1998, 2004)
     - The Huygens ellipse growth of the default front path
       (:ref:`sec:FirePropagation`), with the length-to-width ratio of Anderson
       (1983) and the ellipse of Richards (1990). The ``.lcp`` landscape file
       format read by the fuel map (:ref:`sec:SpatialFuel`).
     - FARSITE moves vertices along the front. FLARE applies the same ellipse
       on the cells of the fire grid, or as the normal speed of the level set
       (:cpp:`erf.fire.levelset.ellipse`).
   * - WRF-SFIRE (Mandel et al. 2011, 2014)
     - The BEHAVE rate of spread is a translation of its ``fire_ros_behave``
       routine (:ref:`sec:ROS_Behave`). Also from WRF-SFIRE: the burn time per
       fuel model (:cpp:`erf.fire.burnout_model = sfire`), the latent heat flux
       formula, the per-fuel wind height,
       the guard band at the edge of the fire grid (:ref:`sec:FireGridEdge`)
       and the perimeter ignition time
       (:cpp:`erf.fire.ignition.polygon_time`).
     - The fire grid sits on any refinement level of the atmosphere. The
       level set is one of two front paths. The interior history of an
       ignited perimeter is built from one perimeter and a constant rate of
       spread (:cpp:`erf.fire.ignition.polygon_interior_ros`); WRF-SFIRE's
       spin-up interpolates arrival times between two observed perimeters
       (Kochanski et al. 2023). The guard band and the latent heat flux are
       always active; the other items are options.
   * - WRF-Fire (Coen et al. 2013; Muñoz-Esparza et al. 2018)
     - The level-set discretisation: fifth-order WENO one-sided derivatives
       near the front, the reinitialisation step
       (:cpp:`erf.fire.levelset.reinit_scheme = wrf`), the two artificial
       viscosities, and the treatment of non-burnable cells under
       :cpp:`erf.fire.levelset.mask_mode = wrf`.
     - In the advection step the WENO acts on one-sided divided differences
       (Jiang and Peng 2000) with the Z weights of Borges et al. (2008).
       WRF-Fire's WENO is flux-form with the Jiang and Shu weights, which FLARE
       keeps in ``reinit_scheme = wrf``. The near-front viscosity defaults to
       0.1 (WRF-Fire 0.4). By default non-burnable cells are walls on the
       level-set path (``mask_mode = wall``).
   * - Community Fire Behavior Model (Jiménez y Muñoz et al. 2026)
     - The heat flux partition :cpp:`erf.fire.heat_flux_partition = cfbm`, the
       smoke source, the wind sampled above the flames
       (:cpp:`erf.fire.wind_sample_ht`), the burn times of the 13 Anderson
       fuel models and the crosswalk from the 40 Scott and Burgan models to
       the 13 (:ref:`sec:FireCouplingNative`, :ref:`sec:ROS_Models`).
     - These are options. The defaults keep FLARE's earlier forms.
   * - ForeFire (Filippi et al. 2009, 2010, 2025)
     - The constants and symbol names of the Balbi et al. (2020) rate of spread
       (:cpp:`erf.fire.balbi.formulation = 2020`) follow ForeFire's
       ``Balbi2020`` model.
     - ForeFire tracks the front with Lagrangian markers in a discrete-event
       scheme and is coupled to the Meso-NH atmospheric model (Filippi et al.
       2009, 2013). FLARE carries the front on a fixed grid and is coupled to
       ERF. In the Balbi (2020) radiant fraction FLARE uses the flame tilt
       angle of the paper's equation C7, and solves for the rate of spread by
       bisection.
   * - ELMFIRE (Lautenberger 2013), Prometheus, Cell2Fire (Pais et al. 2021)
     - No code or data. They are named in :ref:`sec:FirePropagation` as codes
       that use the same ellipse form of the normal speed as FARSITE.
     - Not applicable.
   * - ``wildfire_levelset`` (https://github.com/hgopalan/wildfire_levelset)
     - A standalone AMReX fire code by one of FLARE's developers. The first
       versions of the Rothermel model, the Balbi (2009) model, the level-set
       advection and numerical schemes, the terrain slope, the fuel map
       reader, fuel blending, fire breaks, the fuel moisture time-lag model,
       the moisture of extinction, the Albini spotting model, the Scott
       spotting table and the statistics output were ported from it. The file headers
       name the source file of each.
     - The ported pieces have since changed; the theory pages describe the
       present forms.

Models and data
---------------

The rate-of-spread, fuel, moisture, spotting and crown-fire models are
published models, cited on the page of each: :ref:`sec:ROS_Models`,
:ref:`sec:SpatialFuel`, :ref:`sec:FireFuelMoisture` and
:ref:`sec:FireSpottingCrown`. Each case README names the external data it
uses.

Framework
---------

FLARE runs inside ERF and uses ERF's fire-atmosphere coupling layer
(:ref:`sec:FireCoupling`). ERF is built on AMReX. Please cite the ERF papers
listed in :ref:`HowToCite` when using FLARE.

AI-assisted development
-----------------------

Parts of FLARE's source code, tests and documentation were written with AI
coding assistants: Claude (Anthropic) and, for some commits, GitHub Copilot.
Commits written this way carry a ``Co-Authored-By`` line or an author field
that names the assistant, so ``git log`` shows which they are. These changes enter through
pull requests and run the same regression and unit tests as any other change.
The developers named in the commit history are responsible for the content.

References
----------

- Anderson, H. E. (1983). Predicting wind-driven wild land fire size and shape. USDA Forest Service Research Paper INT-305.
- Balbi, J.-H., Chatelon, F.-J., Morvan, D., Rossi, J.-L., Marcelli, T. and Morandini, F. (2020). A convective-radiative propagation model for wildland fires. International Journal of Wildland Fire, 29(8), 723-738.
- Borges, R., Carmona, M., Costa, B. and Don, W. S. (2008). An improved weighted essentially non-oscillatory scheme for hyperbolic conservation laws. Journal of Computational Physics, 227(6), 3191-3211.
- Coen, J. L., Cameron, M., Michalakes, J., Patton, E. G., Riggan, P. J. and Yedinak, K. M. (2013). WRF-Fire: Coupled weather-wildland fire modeling with the Weather Research and Forecasting model. Journal of Applied Meteorology and Climatology, 52(1), 16-38. https://doi.org/10.1175/JAMC-D-12-023.1
- Filippi, J.-B., Bosseur, F., Mari, C., Lac, C., Le Moigne, P., Cuenot, B., Veynante, D., Cariolle, D. and Balbi, J.-H. (2009). Coupled atmosphere-wildland fire modelling. Journal of Advances in Modeling Earth Systems, 1(4), 11. https://doi.org/10.3894/JAMES.2009.1.11
- Filippi, J.-B., Morandini, F., Balbi, J. H. and Hill, D. R. C. (2010). Discrete event front-tracking simulation of a physical fire-spread model. Simulation, 86(10), 629-646. https://doi.org/10.1177/0037549709343117
- Filippi, J.-B., Pialat, X. and Clements, C. B. (2013). Assessment of ForeFire/Meso-NH for wildland fire/atmosphere coupled simulation of the FireFlux experiment. Proceedings of the Combustion Institute, 34(2), 2633-2640. https://doi.org/10.1016/j.proci.2012.07.022
- Filippi, J.-B., Baggio, R., Paugam, R., Bosseur, F., Leblanc, A. and Alonso-Pinar, A. (2025). ForeFire: A modular, scriptable C++ simulation engine and library for wildland-fire spread. Journal of Open Source Software, 10(116), 8680. https://doi.org/10.21105/joss.08680
- Finney, M. A. (1998, revised 2004). FARSITE: Fire Area Simulator model development and evaluation. USDA Forest Service Research Paper RMRS-RP-4.
- Jiménez y Muñoz, P. A., Frediani, M., Eghdami, M., Rosen, D., Kavulich, M. and Juliano, T. W. (2026). The Community Fire Behavior model for coupled fire-atmosphere modeling: implementation in the Unified Forecast System. Geoscientific Model Development, 19(8), 3035-3052. https://doi.org/10.5194/gmd-19-3035-2026
- Jiang, G.-S. and Peng, D. (2000). Weighted ENO schemes for Hamilton-Jacobi equations. SIAM Journal on Scientific Computing, 21(6), 2126-2143. https://doi.org/10.1137/S106482759732455X
- Kochanski, A. K., Clough, K., Farguell, A., Mallia, D. V., Mandel, J. and Hilburn, K. (2023). Analysis of methods for assimilating fire perimeters into a coupled fire-atmosphere model. Frontiers in Forests and Global Change, 6, 1203578. https://doi.org/10.3389/ffgc.2023.1203578
- Lautenberger, C. (2013). Wildland fire modeling with an Eulerian level set method and automated calibration. Fire Safety Journal, 62, 289-298. https://doi.org/10.1016/j.firesaf.2013.08.014
- Mandel, J., Beezley, J. D. and Kochanski, A. K. (2011). Coupled atmosphere-wildland fire modeling with WRF 3.3 and SFIRE 2011. Geoscientific Model Development, 4, 591-610. https://doi.org/10.5194/gmd-4-591-2011
- Mandel, J., et al. (2014). Recent advances and applications of WRF-SFIRE. Natural Hazards and Earth System Sciences, 14, 2829-2845.
- Muñoz-Esparza, D., Kosović, B., Jiménez, P. A. and Coen, J. L. (2018). An accurate fire-spread algorithm in the Weather Research and Forecasting model using the level-set method. Journal of Advances in Modeling Earth Systems, 10(4), 908-926. https://doi.org/10.1002/2017MS001108
- Pais, C., Carrasco, J., Martell, D. L., Weintraub, A. and Woodruff, D. L. (2021). Cell2Fire: A cell-based forest fire growth model to support strategic landscape management planning. Frontiers in Forests and Global Change, 4, 692706. https://doi.org/10.3389/ffgc.2021.692706
- Richards, G. D. (1990). An elliptical growth model of forest fire fronts and its numerical solution. International Journal for Numerical Methods in Engineering, 30(6), 1163-1179.
