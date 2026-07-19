""" 
YUTI PACKAGE

Simulated lightcurves generated for anything and everything going around a star(s) of your choice.
Just set parameters and go!

(For more information check out the individual components. Also see the README file, or the accompanying tutorials...)

EXAMPLE:

    Initializing a simulator:
    ::sim = Simulator(<Monte Carlo sampling resolution>, <phase sampling resolution>, <length of phase>)
    The Monte Carlo sampling resolution is the number of points to be generated in a unit area of your defined system.
    Its value is correlated with the size of the components defined in the system. An increase in the size of the components
    will increase the resolution of sampling, if this value is kept constant.

    There are four components in Yuti: Planet, Megastructure, Star and Megabeacon. (Note: Megabeacon is a work in progress
    and is not available for use yet.)
    A planet is a spherical/ellipsoidal opaque/translucent object, with no emission properties.
    A star is a spherical/ellipsoidal bright object, with emission profile. It can block other components, but it cannot be
    translucent (yet).
    A megastructure is an arbitrary shaped opaque/translucent object with no emission properties.
    A megabeacon is intended to be an arbitrarily shaped bright object, with emission profile.

    The simplest planet definition is as follows:
    ::pl = Planet(<radius of planet>, <orbital distance>, <inclination>)
    Other parameters can be added for complex systems. See the accompanying examples for the demonstration.
    All units are arbitrary, no unit conversions are made implicitly.

    Simplest definition of a megastructure:
    ::meg = Megastructure(<radius of orbit>, threeD=<3D or not?>, Plcoords=<2D coordinates>, 
        Plcoords_3D_corner = <3D coordinates of corner>, Plcoords_edge_func = <3D edge function>)
    The arbitrary shape defined can be a 3D shape, or a 2D projection, if the projection is already known. The boolean parameter
    should be set accordingly.
    If 2D, the parameter Plcoords should contain the coordinates of the corners defining the arbitrary shape. 
    ( of the form [[x,y,0], [x,y,0], ...])
    If 3D, specify the Plcoords_3D_corner paramter as the 3D coordinates of the corners of the shape. Also specify an
    edge function, which take the corner values as input (when translated/rotated in the simulation), and returns an array of 
    connected edges (of the form [([x,y,z], [x,y,z]), ([x,y,z], [x,y,z]), ([x,y,z], [x,y,z]), ...]). The code will calculate 
    the projection of the shape as the simulation progresses.

    Simplest definition of star
    ::st = Star(<radius of star>, <orbital distance>, <relative brightness>, <inclination>, 
        limb_func=<limb darkening function string>, limb_param=<LD parameters>)
    For simple transit simulations where the star is at the centre of the simulation, orbital distance can be set at 0.

    The components can be added to the simulation by:
    ::sim.add_megs(meg)
    OR
    ::sim.add_megs(pl)

    To run the simulation, two steps are required.
    ::sim.set_up_transit()
    This calculates the trajectory and the projections of various shapes in the simulation. Since these values are independent of the
    Monte-Carlo resolution, therefore, in the event of any parallel processing, this function needs t obe run only once.
    ::sim.simulate_transit()
    This function calculates the resulting illumanted area from a star or a megabeacon, considering all blocking objects. In case of 
    parallel processing, this function should be run on independent threads.

DESCRIPTION:

    aliensims_v6
        Simulator Module: This module contains the details of the simulation and performs the Monte Carlo integration. One or more
        Component objects are added to the Simulator to create the required system.

        Component Objects - 
            Star Module: A star is a spherical/ellipsoidal bright object, with emission profile. It can block other components, but it
            cannot be translucent (yet). This module takes parameters such as size, orbital distance, inclination and relative brightness.
            We can also set chosen limb darkening profiles. For more complex orbits we can set values of eccentricity and periapsis offset. 
            For ellipsoidal stars, we can set values (ra, rb, rc). The star module also has provisions to simulate dynamically deforming 
            systems such as heartbeat stars by specifying a deformation function that changes the values of (ra, rb, rc).

            Planet Module: A planet is a spherical/ellipsoidal opaque/translucent object, with no emission properties. The parameters of 
            the planet can be set, such as size, orbital distance and inclination. For more complex orbits we can set eccentricity and
            the periapsis offset angle. For ellipsoidal systems, we can set values (ra, rb, rc). We can also set opacity value or opacity 
            profile for the planet to simulate atmosphere-like photometric features. The planet module also has provisions to dynamically 
            change the deformation of the planet systems by specifying a deformation function that alters the values of (ra, rb, rc).        
            
            Megastructure Module: The Megastructure module defines an arbitrary shaped opaque/translucent object. The object can be defined as 
            a 3D shape with corners and an edge function. If the projection is already known, then a 2D shape can also be defined as an array
            of corners. Other parameters include the orbital distance of the object, eccentricity and periapsis offset. An opacity value/
            opacity function can also be defined for the megastructure. No dynamically deforming systems can be simulated (yet).

            Megabeacon Module: The Megabeacon module defines an arbitrary shaped luminous objects. This module is currently a work-in-progress
            and will be available in future versions of the simulator.

    SimHistory
        GeomPath: This is a history object that stores the properties of a single Component object during the simulation. This module is 
        usually called in conjunction with the Path Module.


        Path: This is a history object that stores the properties of a Simulation run. This creates multiple GeomPath objects for different 
        components. There are provisions to store the results of the simulation as a .hdf5 file that can be loaded for rendering animations
        and such.

    AnimLibrary

        Transit_Animate Module:
            Just a quick logic to create animated view of transiting lightcurves for better visuals. Feel free to create your own visuals,
            using the Path object returned by simulator, which has everything you need about the trajectory and coordinates. Cheers!

"""

x=0

__all__ = ['GeomPath', 'Path', 'Transit_Animate', 'Simulator', 'Star', 'Megastructure', 'Planet', 'Megabeacon']

