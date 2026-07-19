Yuti.aliensims is the last and deployable version of the transit simulator Yuti. The algorithm uses Monte-Carlo simulation 
to generate transit lightcurves of arbritarily shaped objects around stars and other luminous bodies.
This is the workhorse of the Yuti module.

Components:
    Megastructure: An object with arbitrary shape defined by coordinates, but no relative brightness. Contains opacity profile 
        definitions and all. 
    Star: A spherical or ellipsoidal lumninous shape. Contains relative brightness, limb darkening, distortion parameters.
    Planet: A spherical or ellipsoidal non luminous shape
    Megabeacon: An arbitrary shape luminous object (still in progress)
    Simulator: Contains the properties of the simulation, especially the monte carlo routines. Functions from this module 
        execute the actual computation.
   

Example:
    Here's an example showing how to use the module:

    from Yuti.aliensims_v6 import Simulator, Megastructure

    sim = Simulator(<Monte Carlo Density>, <Frame Resolution>)
    st = Star(<radius>, <orbital distance>)
    pl = Planet(<radius>, <orbital distance>)

    sim.add_megs(st)
    sim.add_megs(pl)
    sim.set_up_transit()
    sim.simulate_transit()

IMPORTANT NOTICE
    This module uses a c++ wrapper for some of the functions. This makes the code run faster. Its compatibility criterions
    are still in the works, so in case of any issues, or uncertain errors, let the authors know.

    You can choose to recompile the inout function using a compatible version of gcc, if you prefer. Install swig and
    run the following lines:

    swig -c++ -python inout.i
    python inout_setup.py build_ext --inplace

Potential Updates:
    Albedo, gravity darkening exponents.
    Define the functions as bezier curves instead of polyhedrons, Will help reduce computation overload. It definitely will
    increase the complexity of the projection code.
    Complex orbits (where the guiding center of the orbiting shape is variable)
    Adaptive grid refinement for in-transit regions of phase
