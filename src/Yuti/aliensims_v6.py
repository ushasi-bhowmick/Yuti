""" 
`Yuti.aliensims` is the last and deployable version of the transit simulator Yuti. The algorithm uses Monte-Carlo simulation 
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
"""

import numpy as np
from scipy.optimize import root_scalar
from scipy.interpolate import interp1d
from .SimHistory import Path
from .inout import in_or_out, calculate_projection, matmul_loop, blocker_set

#sudo mount -t cifs //10.61.43.78/Users/Guest_PSD/Documents/stashed/sh ushasi_mnt/ -o username=Guest_PSD,password=sac123,uid=sac,gid=sac
#we have implemented phase offset but no frame offset. (in any case one needs to fill iether one of them.)

# we have not done Megabeacons yet, coz it will prove to be a challenging endeavour
# we need to implement opacity functions in megastructures. It has been done already for planets
# we have to make documentation for all cases

# further avenues: helical/ personalized orbits, personalized intensity profiles for stars and all

def looped_sim(tup):
    """A very simple multiprocessing component function. Feel free to write your own code for better optimization.
    
    Parameters - 
    :param tup: A tuple containing (<simulation object>, <iteration number>, <a seed value>)

    Returns - 
    A tuple containing (<phase array>, <lightcurve array>) of the simulation run.

    """
    sim = tup[0]
    x = tup[1]
    seedst = tup[2]
    np.random.seed(seedst*x)
    _, frm, lc = sim.simulate_transit()
    return(frm, lc)

#---------------------------------------------------------------------------------------------------------------

class MatrixLoops:
    def __init__(self):
        """This is a parent class containing functions that are needed by the rest of the module. """
        x = 0
    
    def get_truncated_phase(self, ph_arr_pi):
        ph_arr = ph_arr_pi/np.pi
        
        stepl = int(np.around(np.abs(np.min(ph_arr)/2))) if(np.min(ph_arr)/2<0) else 0
        stepm = int(np.around(np.max(ph_arr)/2)) if(np.max(ph_arr)/2 >0) else 0 

        vall = np.sum([-i*(ph_arr<(-i+1))*(ph_arr>=(-i-1)) for i in range(2, stepl*2+1, 2)], axis=0)
        valm = np.sum([i*(ph_arr<=(i+1))*(ph_arr>(i-1)) for i in range(2, stepm*2+1, 2)], axis=0)

        val = valm+vall
        tr_arr = (ph_arr - val)*np.pi

        return(tr_arr)

    def rotate(self, coord, axis, L):
        """Rotate the coordinates about an axis of rotation by some angle. Does not update Plcoords.

        :param axis: axis of rotation [x,y,z]
        :param L: the angle with which it should be rotated
        :param coord: coordinates when using this function on an external set of coordinates. 
        
        """
        
        n1 = axis[0]
        n2 = axis[1]
        n3 = axis[2]
        mat = np.array([[np.cos(L)+n1**2*(1-np.cos(L)), n1*n2*(1-np.cos(L))-n3*np.sin(L), n1*n3*(1-np.cos(L))+n2*np.sin(L)],
                        [n1*n2*(1-np.cos(L))+n3*np.sin(L), np.cos(L)+n2**2*(1-np.cos(L)), n2*n3*(1-np.cos(L))-n1*np.sin(L)],
                        [n1*n3*(1-np.cos(L))-n2*np.sin(L), n2*n3*(1-np.cos(L))+n1*np.sin(L), np.cos(L)+n3**2*(1-np.cos(L))]])

        opmat  = np.matmul(mat, np.transpose(coord))
        return(np.transpose(opmat))
    
    def rotate_matrix(self, axis, L):
        n1 = axis[0]
        n2 = axis[1]
        n3 = axis[2]

        mat = np.array([[np.cos(L)+n1**2*(1-np.cos(L)), n1*n2*(1-np.cos(L))-n3*np.sin(L), n1*n3*(1-np.cos(L))+n2*np.sin(L)],
                        [n1*n2*(1-np.cos(L))+n3*np.sin(L), np.cos(L)+n2**2*(1-np.cos(L)), n2*n3*(1-np.cos(L))-n1*np.sin(L)],
                        [n1*n3*(1-np.cos(L))-n2*np.sin(L), n2*n3*(1-np.cos(L))+n1*np.sin(L), np.cos(L)+n3**2*(1-np.cos(L))]])
        return(mat)
    
    def general_ellipse_equation(self, R, TR, abc = (1,1,1)):
        U = np.array([0,0,1])
        M = np.array([[1/abc[0]**2, 0, 0], [0, 1/abc[1]**2, 0], [0, 0, 1/abc[2]**2]])
        Mr =R.T @ TR.T @ M @ TR @ R

        def func_ellipse(r, th):
            x = r*np.cos(th)
            y = r*np.sin(th)
            Q = np.array([x,y,0])
            one = U.T @ Mr @ Q
            two = (Q.T @ Mr @ Q)*(U.T @ Mr @ U)
            three = (U.T @ Mr @ U)
            return(one**2 - two + three)
            # op = root_scalar(f, bracket=(0, max(abc)))

            # return(op.root)

        return(func_ellipse)

    def frame_calc(self, ph2, nopt, rorb, ecc, w):

        frmarr = []
        rarr = []
        frm = -np.pi
        mnom = 0
        
        while(frm<np.pi):
            r = rorb*(1-ecc**2)/(1+ecc*np.cos(frm - w))
            # omega = np.pi*2*rorb**2*np.sqrt(1-ecc**2)/r**2
            omega = (2*np.pi*(1+ecc*np.cos(frm - w))**2)/((1-ecc**2)**(1.5))
            frmarr.append(frm)
            rarr.append(r)
            frm = frm + omega*1/(nopt*5)
            mnom+=omega

        phase = np.linspace(-np.pi, np.pi, len(rarr)) 
        func = interp1d(phase, rarr, fill_value='extrapolate', kind='quadratic')
        funcfr = interp1d(phase, frmarr, fill_value='extrapolate', kind='quadratic')

        tr_ph2 = self.get_truncated_phase(ph2)
        
        rorb_arr = func(tr_ph2)
        frames = funcfr(tr_ph2)

        # corr_fac = 0.9*(10/self.rorb_arr)**4 #+ (1/0.9)*(8/self.rorb_arr)**4
        # print(np.max(corr_fac))
        # self.rorb_arr = self.rorb_arr - corr_fac

        # self.orb_frm_func = func
        # self.frm_frm_func = interp1d(rarr, frmarr, fill_value='extrapolate', kind='quadratic')
        return(rorb_arr, frames)
        
#---------------------------------------------------------------------------------------------------------------

class Planet(MatrixLoops):
    body_type = 'planet'

    def __init__(self, Rs=0, Rorb=1.0, incl=0.0, isrot = True, rot_vel=1, elevation = 0.0, ecc=0.0, per_off=0.0, ph_offset = 0.0, 
                 o_vel = 1.0, opacity =1):
        
        """ A planet is a spherical/ellipsoidal opaque/translucent object.

        :param Rs: radius of the planet. can be a single value or a tuple (ra, rb, rc)
        :param Rorb: diatance of the planet from the center of the simulation (in arbitrary units)
        :param incl: orbital inclination w.r.t the line-of-sight in radians
        :param isrot: whether the object is rotating. (default rotation axis is y, but can be changed by setting
            rot_axis parameter). Does not affect spherical planets.
        :param rot_vel: rotation velocity as a multiple of the orbital velocity. value of 1 implies 1 rotation =
            1 revolution
        :param elevation: a vertical displacement of the orbit in y direction (may give unreliable results if used 
            along with eccentricity)
        :param ecc: eccentricity of orbit.
        :param per_off: periapsis offset (with eccentric orbit)
        :param ph_offset: a phase offset of the starting point of the simulation. (may be important for systems with 
            more than 2 components)
        :param o_vel: orbital velocity of the planet. (This factor affects systems with more than 2 components)
        :param opacity: opacity value of the planet. (For opacity profiles use function initialize_transparency)

        Functions -
        :initialize_deformation(): Function that inputs a custom deformation function, which can lead to dynamically 
        changing values of ra, rb, rc

        :initialize_transparency(): Function that inputs a custom transparency function / opacity profile.

        """
        
        super(MatrixLoops, self).__init__()
        if(isinstance(Rs, tuple)):
            self.Ra, self.Rb, self.Rc = Rs[0], Rs[1], Rs[2]
            self.issphere = False
            self.deform_mode = 'constant'
        else:
            self.Ra = self.Rb = self.Rc = Rs
            self.issphere = True
            self.deform_mode = 'none'
        
        # geometric parameters
        self.isrot = isrot 
        self.rot_axis = [0,1,0]
        self.rot_vel = rot_vel
        self.o_vel = o_vel
        self.opacity_mode = 'constant' # constant / dynamic
        self.opacity_val = opacity
        self.opacity_func = None  # could be a function with parameters, takes x, y coordinates
        self.opacity_func_params = None

        # orbital parameters
        self.Rorbit = Rorb      # semi major axis of kepler orbit
        self.ph_offset = ph_offset
        self.elevation = elevation
        self.incl = incl
        self.centre = np.zeros(3)
        self.orb_frm_func = None
        self.frm_frm_func = None

        #kepler orbits
        self.ecc = ecc
        self.periapsis_offset = per_off
        self.rot_mode = 'synchronous' #or uniform
        self.plane_lock = True      # whether rotation axis angle is locked to the obital plane
        self.dynamic_func = 0 # parameters: dynamic function for change in radius. 1st parameter must be coordinates of orbit
        self.dynamic_constant_param = []
        self.dynamic_frame_param = []

        self.circ_res = 400
        th = np.linspace(0, 2*np.pi, self.circ_res)
        self.Plcoords = np.transpose(np.asarray([self.Ra*np.cos(th), self.Rb*np.sin(th), np.zeros(self.circ_res)]))

        # simulation variables
        self.sim_centre = []
        self.sim_Plcoords = []
        self.blocker_mask = []
        self.sim_ra = 0
        self.sim_rb = 0
        self.sim_rc = 0
        self.sim_thm = 0
        self.rorb_arr = []
        self.frames = []
        self.phase = []
        self.shape_bb_rad = 0
        self.change_proj = True

        self.changing_projections()

    def changing_projections(self):
        if(self.issphere == True): self.change_proj = False
        elif(self.isrot == False): self.change_proj = False
        else: self.change_proj = True
        
    def translate(self, f_i, coord=np.nan):
        """ translate Plcoords by some distance determined by the angle. Translate according to the frame

        :param frm: the angle which dtermines its location in the trajectory.
        :param coord: for external use.

        """
        
        kep_corr = self.rorb_arr[f_i]
        
        xt = kep_corr*np.sin(self.frames[f_i])
        zt = kep_corr*np.cos(self.incl)*np.cos(self.frames[f_i])
        yt = self.elevation+kep_corr*np.sin(self.incl)*np.cos(self.frames[f_i])
 
        temp = np.asarray([[xt+el[0], yt+el[1], zt+el[2]] for el in coord])
        return(temp,np.asarray([self.centre[0]+xt, self.centre[1]+yt, self.centre[2]+zt]))

    def initialize_deformation(self, deform_func, deform_static_params=(), deform_dynamic_params=()):
        """ A function that helps input a custom deformation function. The custom function should return (ra, rb, rc)
        for a particular frame. The first argument of the function should be the index of the frame. The function can 
        take static inputs (as a tuple), which are parameters that do not change during the simulation. The function also 
        takes dynamic parameters. These are parameters that change for each fram of the simulation and must be input as a
        tuple of arrays (arr1, arr2).

        :param deform_func: the deformation function
        :param deform_static_params: the static parameters (a tuple of values)
        :param deform_dynamic_params: dynamic parameters (a tuple of arrays)


        """
        self.deform_mode = 'dynamic'
        self.issphere = False
        self.dynamic_func = deform_func
        self.dynamic_constant_param = deform_static_params
        self.dynamic_frame_param = deform_dynamic_params

    def initialize_transparency(self, opacity_func, opacity_func_param=()):
        """ A function that helps input a custom opacity function. The first and second parameters of the function should be 
        x and y coordinates (as a 1D array). The function should give a opacity value for each input coordinate (between
        0 and 1, where 1 implies completely opaque, and 0 implies completely transparent).

        :opacity_func: the opacity function
        :opacity_func_param: extra parameters passed to the opacity function
        
        """
        self.opacity_mode = 'dynamic'
        self.opacity_func = opacity_func
        self.opacity_func_params = opacity_func_param
       
    def set_frames(self, phase):
        nopt = len(phase)

        temp = phase - self.ph_offset
        tmplen = temp[-1] - temp[0]
        corr_phase = np.linspace(temp[0], tmplen*self.o_vel+temp[0], nopt)
        self.phase = corr_phase

        # set up transit for eccentric systems
        if(self.ecc>0):
            self.rorb_arr, self.frames = self.frame_calc(corr_phase, nopt, self.Rorbit, self.ecc, self.periapsis_offset)
        else:
            self.frames = corr_phase
            self.rorb_arr = self.Rorbit*np.ones(nopt)

    def orbit_insertion(self, fi):

        # frame = self.frames[fi]

        if(self.issphere):
            translated_proj, cntr = self.translate(fi, self.Plcoords)   
            self.sim_centre = cntr
            self.sim_Plcoords = translated_proj
            self.sim_ra, self.sim_rb, self.sim_rc, self.sim_thm = self.Ra, self.Rb, self.Rc, 0

        elif(self.change_proj==False and fi>1):
            translated_proj, cntr = self.translate(fi, self.sim_Plcoords-self.sim_centre)
            self.sim_centre = cntr
            self.sim_Plcoords = translated_proj

        else:
            a, b, c, thm = self.general_ellipsoidal_body(self.incl, fi)
            th = np.linspace(-np.pi, np.pi, 400)
            oblique_rotated_proj = [[a*np.cos(t), b*np.sin(t), 0] for t in th]
            oblique_rotated_proj = self.rotate(oblique_rotated_proj, [0,0,1], thm)

            translated_proj, cntr = self.translate(fi, oblique_rotated_proj)
            self.sim_centre = cntr
            self.sim_Plcoords = translated_proj
            self.sim_ra, self.sim_rb, self.sim_rc, self.sim_thm = a, b, c, thm

    def general_ellipsoidal_body(self, incl, fi):
        
        if(self.deform_mode=='constant'): 
            a, b, c = self.Ra, self.Rb, self.Rc

        if(self.deform_mode=='dynamic'): # function to change ra, rb, rc
           a,b,c = self.dynamic_func(fi, self.dynamic_constant_param, self.dynamic_frame_param)
                           
        mnr = min(a,b,c)
        mxr = max(a,b,c)

        if(self.deform_mode != 'none'):
            incmat = self.rotate_matrix([1,0,0], -incl)
            if(self.isrot==True and self.rot_mode=='synchronous'): trnmat = self.rotate_matrix([0,1,0], self.rot_vel*self.frames[fi])
            elif(self.isrot==True and self.rot_mode=='uniform'): trnmat = self.rotate_matrix([0,1,0], self.rot_vel*self.phase[fi])
            else: trnmat = np.array([[1,0,0],[0,1,0],[0,0,1]])

            ell_func = self.general_ellipse_equation(incmat, trnmat, (a,b,c))
            th = np.linspace(-np.pi, np.pi, 300)
            r = []

            if(mxr == mnr): 
                a = b = mxr
                thm = 0

            for t in th:
                op = root_scalar(ell_func, args=(t), bracket=(mnr, mxr))
                r.append(op.root)

            r = np.array(r)

            # get the new a and b
            b = np.min(r)
            a = np.max(r)
            thm = th[np.argmax(r)]

        else:
            thm = 0
  
        return(a, b, c, thm)


class Megastructure(MatrixLoops):
    body_type = 'megastructure'

    def __init__(self, Rorb=1.0, threeD = False, Plcoords=[], Plcoords_3D_corner=[], Plcoords_edge_func=None, isrot = False, rot_vel=1, incl=0.0, 
                 elevation = 0.0, ecc=0.0, per_off=0.0, ph_offset = 0.0, o_vel = 1.0, opacity = 1):

        """ A megastructure is an arbitrary shaped opaque/ translucent object.

        :param Rorb: Radius of the orbit. For eccentric orbits put semi-major axis
        :param threeD: If True the input shape is a 3D shape (the code will calculate projection based on Plcoords_3D_corner
            and Plcoords_edge_func). If False the input shape is assumed a 2D shape, and the shape is given as Plcoords parameter.
        :param Plcoords: If the shape is 2D, then it is input here as a 2D array of corners [[x,y,0], [x,y,0], ...]
        :param Plcoords_3D_corner: If the shape is 3D, the corners are input here as a 2D array [[x,y,z], [x,y,z], ...]
        :param Plcoords_edge_func: If the shape is 3D the edges connecting the corners are input as a function. The function takes 
            as input the Plcoords_3D_corner array, and returns an array of connected edges of the form [([x,y,z], [x,y,z]), ([x,y,z], [x,y,z]), ...]
        :param isrot: If True the shape is assumed rotating with a changing area of projection.
        :param rot_vel: Rotation velocity of the shape. If 1 then orbital velocity = rotation velocity
        :param incl: Inclination of the orbit with respect to line of sight.
        :param elevation: displacement of the orbit along y direction.
        :param ecc: eccentricity of orbit
        :param per_off: periapsis offset or argument of periastron for eccentric orbit
        :param ph_offset: Initial offset along the orbit at the starting point. Useful for multi-component systems with more than 2 
            components
        :param o_vel: Orbital velocity (may be useful for multi-component systems)
        :param opacity: opacity value for the megastructure. (for opacity profile use initialize_transparency)

        Functions:
        :initialize_transparency(): Function that inputs a custom transparency profile or an opacity function. Not properly implemented
            for 3D geometries (yet)
        :regular_polygons_2d(): Simple function to create a 2d regular polygon as a transiting shape
        """

        super(MatrixLoops, self).__init__()

        # geometric parameters
        self.isrot = isrot
        self.rot_axis = [0,1,0]
        self.rot_vel = rot_vel
        self.o_vel = o_vel
        self.threeD = threeD
        self.Plcoords_3D_corner = Plcoords_3D_corner
        self.Plcoords_3D_edge = Plcoords_edge_func
        self.Plcoords = Plcoords
        self.opacity_mode = 'constant' # constant / dynamic
        self.opacity_val = opacity
        self.opacity_func = None  # could be a function with parameters, takes x, y coordinates
        self.opacity_func_params = None

        # orbital parameters
        self.Rorbit = Rorb      # semi major axis of kepler orbit
        self.ph_offset = ph_offset
        self.elevation = elevation
        self.incl = incl
        self.centre = np.zeros(3)        
        
        #kepler orbits
        self.ecc = ecc
        self.periapsis_offset = per_off
        self.rot_mode = 'uniform'
        self.plane_lock = True      # whether rotation axis angle is locked to the obital plane

        # simulation variables
        self.sim_centre = []
        self.sim_Plcoords = []
        self.blocker_mask = []
        self.sim_Plcoords_3D_corner = []
        self.rorb_arr = []
        self.frames = []
        self.phase = []
        self.shape_bb_rad = 0
        self.change_proj = True

        self.changing_projections()

        # add a factor for changing shapes in transits

    def changing_projections(self):
        if(self.isrot == False): self.change_proj = False
        else: self.change_proj = True

    def initialize_transparency(self, opacity_func, opacity_func_param=()):
        """ A function that helps input a custom opacity function. The first and second parameters of the function should be 
        x and y coordinates (as a 1D array). The function should give a opacity value for each input coordinate (between
        0 and 1, where 1 implies completely opaque, and 0 implies completely transparent). This feature can currently implement
        a variable opacity profile along a 2D projection. Opacity profiles for 3D structure has not been implemented properly.

        :opacity_func: the opacity function
        :opacity_func_param: extra parameters passed to the opacity function, (passed as an iterable)
        
        """
        self.opacity_mode = 'dynamic'
        self.opacity_func = opacity_func
        self.opacity_func_params = opacity_func_param

    def megastructure_checks(self):

        # three D consistency
        if(self.threeD):
            if(len(self.Plcoords_3D_corner) == 0): print(" no 3D corners. ")
            try: self.Plcoords_3D_edge(self.Plcoords_3D_corner)
            except: print(" edge function incorrectly defined ")

            maxval = max(np.max(self.Plcoords_3D_corner, axis=0) - np.min(self.Plcoords_3D_corner, axis=0))
            # if(maxval>self.Rorbit): print(" orbit is smaller than the dimensions of object. ")

        # two D consistency
        else:
            if(len(self.Plcoords) == 0):
                print(" no corners for 2D shape ")
            
            maxval = max(np.max(self.Plcoords, axis=0) - np.min(self.Plcoords, axis=0))
            # if(maxval>self.Rorbit): print(" orbit is smaller than the dimensions of object. ")

        # relative brightness check
        if(self.relb<0):
            print(" negative relative brightness ")
       
    def regular_polygons_2d(self, rad, no_of_sides):
        """Generate regular polygons like triangles, hexagons...

        :param rad: radius of enclosing circle of polygon
        :param no_of_sides: how many sided polygon is needed?
        
        """
        ang = 2*np.pi/no_of_sides
        coord = []
        for i in range(no_of_sides):
            x = rad*np.cos(ang*i)
            y = rad*np.sin(ang*i)
            coord.append([x,y,0])
        self.Plcoords = np.array(coord)
        return(np.array(coord))

    def calculate_projection_subray_cpp(self, geom_corner, geom_edges):
        boundary_pt = calculate_projection(geom_corner[:,0], geom_corner[:,1], geom_corner[:,2], geom_edges[:,0,0],  
                        geom_edges[:,0,1], geom_edges[:,0,2], geom_edges[:,1,0], geom_edges[:,1,1], geom_edges[:,1,2])
        boundary_pt = [[boundary_pt[i], boundary_pt[i+1], 0] for i in range(0,len(boundary_pt),2)]
        self.Plcoords = np.array(boundary_pt)
        return(boundary_pt)
  
    def set_frames(self, phase):
        nopt = len(phase)

        temp = phase - self.ph_offset
        tmplen = temp[-1] - temp[0]
        corr_phase = np.linspace(temp[0], tmplen*self.o_vel+temp[0], nopt)
        self.phase = corr_phase

        # set up transit for eccentric systems
        if(self.ecc>0):
            self.rorb_arr, self.frames = self.frame_calc(corr_phase, nopt, self.Rorbit, self.ecc, self.periapsis_offset)
        else:
            self.frames = corr_phase
            self.rorb_arr = self.Rorbit*np.ones(nopt)

    def translate(self, f_i, coord=np.nan):
        """ translate Plcoords by some distance determined by the angle. Translate according to the frame

        :param frm: the angle which dtermines its location in the trajectory.
        :param coord: for external use.

        """
        
        kep_corr = self.rorb_arr[f_i]
        
        xt = kep_corr*np.sin(self.frames[f_i])
        zt = kep_corr*np.cos(self.incl)*np.cos(self.frames[f_i])
        yt = self.elevation+kep_corr*np.sin(self.incl)*np.cos(self.frames[f_i])
 
        temp = np.asarray([[xt+el[0], yt+el[1], zt+el[2]] for el in coord])
        return(temp,np.asarray([self.centre[0]+xt, self.centre[1]+yt, self.centre[2]+zt]))

    def orbit_insertion(self, fi):

        # frame = self.frames[fi]

        if self.threeD:
            if(self.change_proj==False and fi>1):
                self.sim_Plcoords_3D_corner, _ = self.translate(fi, self.sim_Plcoords_3D_corner-self.sim_centre) # only for representation
                translated_proj, cntr = self.translate(fi, self.sim_Plcoords-self.sim_centre)
                
                self.sim_centre = cntr
                self.sim_Plcoords = translated_proj

            else:
                if(self.isrot and self.rot_mode=='synchronous'):   
                    rotated_stuff = self.rotate(self.Plcoords_3D_corner, self.rot_axis, self.rot_vel*self.frames[fi])
                elif(self.isrot and self.rot_mode=='uniform'):   
                    rotated_stuff = self.rotate(self.Plcoords_3D_corner, self.rot_axis, self.rot_vel*self.phase[fi])
                else: rotated_stuff = self.Plcoords_3D_corner

                if (self.incl and self.plane_lock): oblique_rotated_stuff = self.rotate(rotated_stuff, [1,0,0], self.incl)
                else: oblique_rotated_stuff = rotated_stuff

                oblique_rotated_proj = self.calculate_projection_subray_cpp(oblique_rotated_stuff, self.Plcoords_3D_edge(oblique_rotated_stuff))

                self.sim_Plcoords_3D_corner, _ = self.translate(fi, oblique_rotated_stuff) # only for representation
                translated_proj, cntr = self.translate(fi, oblique_rotated_proj)
                
                self.sim_centre = cntr
                self.sim_Plcoords = translated_proj

        else:
            if(self.change_proj==False and fi>1):
                translated_proj, cntr = self.translate(fi, self.sim_Plcoords-self.sim_centre)
                
                self.sim_centre = cntr
                self.sim_Plcoords = translated_proj

            else:
                if(self.isrot and self.rot_mode=='synchronous'): 
                    rotated_stuff = self.rotate(self.Plcoords, self.rot_axis, self.rot_vel*self.frames[fi])
                elif(self.isrot and self.rot_mode=='uniform'): 
                    rotated_stuff = self.rotate(self.Plcoords, self.rot_axis, self.rot_vel*self.phase[fi])
                else: rotated_stuff = self.Plcoords

                if (self.incl and self.plane_lock): oblique_rotated_proj = self.rotate(rotated_stuff, [1,0,0], self.incl)
                else: oblique_rotated_proj = rotated_stuff

                translated_proj, cntr = self.translate(fi, oblique_rotated_proj)
                
                self.sim_centre = cntr
                self.sim_Plcoords = translated_proj
       
    
class Star(MatrixLoops):
    body_type = 'star'

    def __init__(self, Rs=0, Rorb=1.0, relb=1, incl=0.0, isrot = False, rot_vel=1, elevation = 0.0, ecc=0.0, per_off=0.0, ph_offset = 0.0, 
                 o_vel = 1.0, limb_func=None, limb_param=[]):

        """ A star is a spherical/ellipsoidal luminous object.

        :param Rs: radius of the star. can be a single value or a tuple (ra, rb, rc)
        :param Rorb: diatance of the star from the center of the simulation (in arbitrary units). value can be set
            as 0.
        :param relb: relative brightness of the star (important for multi-star systems)
        :param incl: orbital inclination w.r.t the line-of-sight in radians
        :param isrot: whether the object is rotating. (default rotation axis is y, but can be changed by setting
            rot_axis parameter). Does not affect spherical stars.
        :param rot_vel: rotation velocity as a multiple of the orbital velocity. value of 1 implies 1 rotation =
            1 revolution
        :param elevation: a vertical displacement of the orbit in y direction (may give unreliable results if used 
            along with eccentricity)
        :param ecc: eccentricity of orbit.
        :param per_off: periapsis offset (with eccentric orbit)
        :param ph_offset: a phase offset of the starting point of the simulation. (may be important for systems with 
            more than 2 components)
        :param o_vel: orbital velocity of the star. (This factor affects systems with more than 2 components)
        :limb_func: choice of limb darkening function (none / quad / nlin / pow2)
        :limb_param: associated limb darkening parameters for the limb darkening function

        Functions -
        :initialize_deformation(): Function that inputs a custom deformation function, which can lead to dynamically 
        changing values of ra, rb, rc
        :init_variant_brightness(): For input of a custom relative brightness for a star. It can be an array with orbital 
            phase and rel-b values. This is for brightness varying as a function of orbital phase. For variations across
            the stellar surface write a custom limb darkening function

        """
        
        super(MatrixLoops, self).__init__()
        if(isinstance(Rs, tuple)):
            self.Ra, self.Rb, self.Rc = Rs[0], Rs[1], Rs[2]
            self.issphere = False
            self.deform_mode = 'constant'
        else:
            self.Ra = self.Rb = self.Rc = Rs
            self.issphere = True
            self.deform_mode = 'none'
        
        # geometric parameters
        self.isrot = isrot
        self.rot_axis = [0,1,0]
        self.rot_vel = rot_vel
        self.o_vel = o_vel
        self.relb = relb
        self.relb_func = None

        # orbital parameters
        self.Rorbit = Rorb      # semi major axis of kepler orbit
        self.ph_offset = ph_offset
        self.elevation = elevation
        self.incl = incl
        self.centre = np.zeros(3)
        self.orb_frm_func = None
        self.frm_frm_func = None

        #kepler orbits
        self.ecc = ecc
        self.periapsis_offset = per_off
        self.rot_mode = 'synchronous'
        self.plane_lock = True      # whether rotation axis angle is locked to the obital plane
        self.dynamic_func = None # parameters: dynamic function for change in radius. 1st parameter must be coordinates of orbit
        self.dynamic_constant_param = []
        self.dynamic_frame_param = []

        self.circ_res = 400
        th = np.linspace(0, 2*np.pi, self.circ_res)
        self.Plcoords = np.transpose(np.asarray([self.Ra*np.cos(th), self.Rb*np.sin(th), np.zeros(self.circ_res)]))

        # simulation variables
        self.sim_centre = []
        self.sim_Plcoords = []
        self.rorb_arr = []
        self.frames = []
        self.phase = []
        self.sim_ra = 0
        self.sim_rb = 0
        self.sim_rc = 0
        self.sim_thm = 0
        self.sim_relb = 1
        self.shape_bb_rad = 0
        self.change_proj = True

        # brightness parameter
        self.ran_x = []
        self.ran_y = []
        self.big_x_arr = []
        self.big_y_arr = []
        self.blocker_mask = []
        self.bright = []
        self.lmb_val = limb_param
        self.lmb_model = limb_func
        self.lmb_func = self.quad_LD

        self.changing_projections()
        self.select_ld()

    #--------------------------------------------------------------------------

    def select_ld(self):
        if(self.lmb_model == None): self.lmb_func = self.no_LD
        if(self.lmb_model == 'quad'): self.lmb_func = self.quad_LD
        elif(self.lmb_model == 'nlin'): self.lmb_func = self.nlin_LD
        elif(self.lmb_model == 'pow2'): self.lmb_func = self.pow2_LD

    def no_LD(self, r):
        return(np.ones_like(r))

    def quad_LD(self, r, u1, u2):
        I = 1 - u1*(1 - np.sqrt(1 - r**2)) - u2*(1 - np.sqrt(1 - r**2))**2
        return(I)
    
    def nlin_LD(self, r, a, b, c, d):
        I = 1 - a*(1 - np.sqrt(1 - r**2)**(1/2)) - b*(1 - np.sqrt(1 - r**2)) - c*(1 - np.sqrt(1 - r**2)**(3/2)) - d*(1 - np.sqrt(1 - r**2)**2)
        return(I)
    
    def pow2_LD(self, r, c, alph):
        I = 1 - c*(1 - np.sqrt(1 - r**2)**alph)
        return(I)

    def changing_projections(self):
        if(self.issphere == True): self.change_proj = False
        elif(self.isrot == False and self.deform_mode!='dynamic'): self.change_proj = False
        else: self.change_proj = True

    def init_variant_brightness(self, phase, relb):
        self.relb_func = interp1d(phase, relb, fill_value='extrapolate')

    #---------------------------------------------------------------------------
             
    def initialize_deformation(self, deform_func, deform_static_params=None, deform_dynamic_params = None):
        """ A function that helps input a custom deformation function. The custom function should return (ra, rb, rc)
        for a particular frame. The first argument of the function should be the index of the frame. The function can 
        take static inputs (as a tuple), which are parameters that do not change during the simulation. The function also 
        takes dynamic parameters. These are parameters that change for each fram of the simulation and must be input as a
        tuple of arrays (arr1, arr2).

        :param deform_func: the deformation function
        :param deform_static_params: the static parameters (a tuple of values)
        :param deform_dynamic_params: dynamic parameters (a tuple of arrays)

        """

        self.deform_mode = 'dynamic'
        self.issphere = False
        self.dynamic_func = deform_func
        self.dynamic_constant_param = deform_static_params
        self.dynamic_frame_param = deform_dynamic_params

    def refresh_mc_points(self, na, nb, rot = 0):
        # eliminate points not in the correponding ellipse.

        msk = self.big_x_arr**2 > (1 - self.big_y_arr**2/nb**2)*na**2
        nxarr = np.ma.array(self.big_x_arr, mask=msk).compressed()
        nyarr = np.ma.array(self.big_y_arr, mask=msk).compressed()

        self.bright = self.lmb_func(np.sqrt(nxarr**2/(na**2)+nyarr**2/(nb**2)), *self.lmb_val)
 
        # rotate the points about z axis when needed
        mat = self.rotate_matrix([0,0,1], rot)
        op = np.array(matmul_loop(mat.reshape(-1), nxarr, nyarr, np.zeros(len(nxarr))))
        op = op.reshape(len(nxarr), 3)
        # op = self.rotate(np.transpose([nxarr, nyarr, 0]), [0,0,1], rot)
        # print(op.shape)
       
        nxarr = np.array(op)[:,0]
        nyarr = np.array(op)[:,1]

        self.ran_x = np.array(nxarr)
        self.ran_y = np.array(nyarr)
        return 0

    def generate_max_random(self, mc_bb, mc_rho, tol=0.3):
        """ Random number generation of star. A generic stellar projection is mostly a circle, but also can be an 
            ellipse. We first generate a circle star of radius max (Ra, Rb), generate random points on it in accordance 
            to limb darkening probability distribution, then cut out the ellipse from it. 
            
            :param tol: We need to generate extra points because the cutting out of ellipse will remove some points. 
                        If lesser points are generated, we can simplt increase this tolerance parameter.
        """

        # get the rho parameter        
        no_pt = int(mc_rho*np.pi*mc_bb**2)

        # print('random numbers:', no_pt)
        
        ran_th=2*np.pi*np.random.rand(no_pt)
        ran_rad = mc_bb*np.sqrt(np.random.rand(no_pt))

        self.big_x_arr = ran_rad*np.cos(ran_th)
        self.big_y_arr = ran_rad*np.sin(ran_th)

        # eliminate points not in the correponding ellipse.
        self.ran_x = self.big_x_arr
        self.ran_y = self.big_y_arr

        if(self.issphere==True):
            self.refresh_mc_points(self.Ra, self.Rb)

        elif(self.deform_mode=='constant' and self.isrot==False): 
            self.refresh_mc_points(self.Ra, self.Rb)

    def translate(self, f_i, coord=np.nan):
        """ translate Plcoords by some distance determined by the angle. Translate according to the frame

        :param frm: the angle which dtermines its location in the trajectory.
        :param coord: for external use.

        """
        
        kep_corr = self.rorb_arr[f_i]
        
        xt = kep_corr*np.sin(self.frames[f_i])
        zt = kep_corr*np.cos(self.incl)*np.cos(self.frames[f_i])
        yt = self.elevation+kep_corr*np.sin(self.incl)*np.cos(self.frames[f_i])
 
        temp = np.asarray([[xt+el[0], yt+el[1], zt+el[2]] for el in coord])
        return(temp,np.asarray([self.centre[0]+xt, self.centre[1]+yt, self.centre[2]+zt]))

    def set_frames(self, phase):
        nopt = len(phase)

        temp = phase - self.ph_offset
        tmplen = temp[-1] - temp[0]
        corr_phase = np.linspace(temp[0], tmplen*self.o_vel+temp[0], nopt)
        self.phase = corr_phase

        # set up transit for eccentric systems
        if(self.ecc>0):
            self.rorb_arr, self.frames = self.frame_calc(corr_phase, nopt, self.Rorbit, self.ecc, self.periapsis_offset)
        else:
            self.frames = corr_phase
            self.rorb_arr = self.Rorbit*np.ones(nopt)

    def orbit_insertion(self,fi):

        if(self.issphere):
            translated_proj, cntr = self.translate(fi, self.Plcoords)   
            self.sim_centre = cntr
            self.sim_Plcoords = translated_proj
            self.sim_ra, self.sim_rb, self.sim_rc, self.sim_thm = self.Ra, self.Rb, self.Rc, 0

        elif(self.change_proj==False and fi>1):
            translated_proj, cntr = self.translate(fi, self.sim_Plcoords-self.sim_centre)
            self.sim_centre = cntr
            self.sim_Plcoords = translated_proj

        else:
            a, b, c, thm = self.general_ellipsoidal_body(self.incl, fi)
            th = np.linspace(-np.pi, np.pi, 400)
            oblique_rotated_proj = [[a*np.cos(t), b*np.sin(t), 0] for t in th]
            oblique_rotated_proj = self.rotate(oblique_rotated_proj, [0,0,1], thm)

            translated_proj, cntr = self.translate(fi, oblique_rotated_proj)
            self.sim_centre = cntr
            self.sim_Plcoords = translated_proj
            self.sim_ra, self.sim_rb, self.sim_rc, self.sim_thm = a, b, c, thm

    def general_ellipsoidal_body(self, incl, fi):

        if(self.deform_mode=='constant'): 
            a, b, c = self.Ra, self.Rb, self.Rc

        elif(self.deform_mode=='dynamic'): # function to change ra, rb, rc
           a,b,c = self.dynamic_func(fi, self.dynamic_constant_param, self.dynamic_frame_param)
                           
        mnr = min(a,b,c)
        mxr = max(a,b,c)


        if(self.deform_mode != 'none'):
            incmat = self.rotate_matrix([1,0,0], -incl)
            if(self.isrot==True and self.rot_mode=='synchronous'): trnmat = self.rotate_matrix([0,1,0], self.rot_vel*self.frames[fi])
            elif(self.isrot==True and self.rot_mode=='uniform'): trnmat = self.rotate_matrix([0,1,0], self.rot_vel*self.phase[fi])
            else: trnmat = np.array([[1,0,0],[0,1,0],[0,0,1]])

            ell_func = self.general_ellipse_equation(incmat, trnmat, (a,b,c))
            th = np.linspace(-np.pi, np.pi, 300)
            r = []
            
            for t in th:
                op = root_scalar(ell_func, args=(t), bracket=(mnr, mxr))
                r.append(op.root)

            r = np.array(r)

            # get the new a and b
            b = np.min(r)
            a = np.max(r)
            thm = th[np.argmax(r)]

        else:
            thm = 0

        # print(a, b, c)
  
        return(a, b, c, thm)

        
class Megabeacon(MatrixLoops):
    def __init__(self):
        super(MatrixLoops, self).__init__()
        x = 0

#---------------------------------------------------------------------------------------------------------------

class Simulator:

    def __init__(self, mc_rho, phase_nopt, phase_length = np.pi, isanimated = False):

        """ Simulator Module - This module takes input as various component objects and runs a Monte-Carlo simulation
            which gives a transit lightcurve.

        :param mc_rho: density of Monte-Carlo sampling points. The same density will be used to sample all luminous objects. Note that 
            it depends on the absolute size of the component objects
        :param phase_nopt: Number of points to sample in phase (or time). 
        :param phase_length: length of the phase (from -x to x)
        :param isanimated: if True, the Monte-Carlo random points generated for each frame will be saved. (not recommended unless
            animation gif is made)

        """

        self.megs = []
        self.lc = []

        # simulation resolution paremeters
        self.mc_rho = mc_rho

        # phase parameters
        self.phase_length = phase_length
        self.phase_nopt = phase_nopt
        self.phase = self.phase_length*np.linspace(-1, 1, int(phase_nopt))

        # history and others
        self.road = Path(0)
        self.isanimated = isanimated
           
    def add_megs(self,meg):
        """Add a megastructure object to the simulator
        """
        # meg.calculate_bb()
        meg.set_frames(self.phase)
        self.megs.append(meg)

    def in_or_out_of_circle(self, refx, refy, meg):     # or sphere
        
        distarr = np.sqrt((refx-meg.sim_centre[0])**2 + (refy-meg.sim_centre[1])**2)<meg.Ra
        return(np.array(distarr, dtype = 'int'))
            
    def monte_carlo_multi(self, refmeg, meg_arr): 
        """IMPORTANT NOTICE
        This module uses a C++ wrapper for the in_or_out function. This helps the coderun much faster. If there's
        compatibility issues or any such errors, contact me.
        """

        # each row of dist contains 1/0 of each random point for one megastructure
        dists=[]
        # print(meg_arr)
        
        sim_ranx = refmeg.ran_x + refmeg.sim_centre[0]
        sim_rany = refmeg.ran_y + refmeg.sim_centre[1]

        # blocked starlight
        for meg in meg_arr:
    
            if(meg.body_type=='planet' or meg.body_type=='star'):
                if(meg.issphere): # means spherical planet
                    distarr = self.in_or_out_of_circle(sim_ranx, sim_rany, meg)
                else:
                    distarr = in_or_out(sim_ranx, sim_rany, meg.sim_Plcoords[:,0], meg.sim_Plcoords[:,1])

            else:
                distarr = in_or_out(sim_ranx, sim_rany, meg.sim_Plcoords[:,0], meg.sim_Plcoords[:,1])

            if(meg.body_type=='planet'):      
                if(meg.opacity_mode == "constant"): 
                    distarr = distarr*meg.opacity_val
                else:
                    # print(meg.sim_centre)
                    val = meg.opacity_func(sim_ranx-meg.sim_centre[0], sim_rany-meg.sim_centre[1], *meg.opacity_func_params)
                    distarr = val*distarr

            if(meg.body_type=='megastructure'):
                if(meg.opacity_mode == "constant"): 
                    distarr = distarr*meg.opacity_val
                else:
                    val = meg.opacity_func(sim_ranx, sim_rany, meg.sim_Plcoords, *meg.opacity_func_params)
                    distarr = val*distarr

            dists.append(distarr)

        tmp = np.sum(np.asarray(dists), axis=0)
        block_frac = tmp*(tmp<=1) + (tmp>1)
        final_star_illum = (refmeg.bright - block_frac*refmeg.bright)*refmeg.sim_relb
        ill_star_points = np.sum(final_star_illum)
        
        return(ill_star_points)

    def set_up_transit(self):
        """ Splitting up the simulate transit function into two parts. Because it is pointless to recalculate the 
            orbit insertions and all for each iteration of the simulation in case we do multiprocessing. """

        # self.simulator_checks()

        # refresh the path variables and empty the history
        self.road = Path(len(self.megs))
        self.road.set_history(self.megs)

        star_matrix = [1 if(meg.body_type=='star') else 0 for meg in self.megs]
        

        # frame iteration
        for f_i in range(self.phase_nopt):

            max_all = []

            for meg,i in zip(self.megs, range(len(self.megs))):  
                #orbit insertion
                # st = time()

                meg.orbit_insertion(f_i)
                # if(f_i == 500): print("ch1", time()-st)
                self.road.add_frame_for_geom(meg, i)
                # if(f_i == 500): print("ch2", time()-st)
                meg.sim_max = np.max(meg.sim_Plcoords, axis=0)
                meg.sim_min = np.min(meg.sim_Plcoords, axis=0)
                max_all.append(np.concatenate((meg.sim_max, meg.sim_min), axis=0))
                # if(f_i == 500): print("ch3", time()-st)

            max_all = np.array(max_all)

            block_arr = blocker_set(star_matrix, max_all[:,0], max_all[:,1], max_all[:,2], max_all[:,3], max_all[:,4], max_all[:,5])
            block_arr = np.array(block_arr, dtype='bool')            
            block_arr = block_arr.reshape((np.sum(star_matrix), len(self.megs)))

            i = 0
            for meg in self.megs:
                if(meg.body_type=='star'):
                    # print(meg.relb_func==None)
                    if(meg.relb_func==None): meg.relb = np.ones(self.phase_nopt)
                    else: meg.relb = meg.relb_func(meg.phase)
                    meg.blocker_mask.append(block_arr[i])
                    i+=1


        for el in self.road.geomlist: el.generate_bb()

    def simulate_transit(self):
        """Run one iteration of the simulation. This involves bringing the megastructure to the 
            right orbit and orientation, then run monte carlo multi on it.

            Returns - 
            simulation history as a path object, the array of phase values, the array of lightcurve flux values.
        """
        
        # initialise random numbers
        points_arr = []
        sum_random = 0

        for meg,i in zip(self.megs,range(len(self.megs))):
            if(meg.body_type=='star'):
                meg.generate_max_random(self.road.geomlist[i].bb_rad, self.mc_rho)
                sum_random+=len(meg.ran_x)
                # print(len(meg.big_x_arr))


        # for each frame
        for i in range(len(self.phase)):  

            phase_illum = 0

            # for each structure
            for meg, histmeg in zip(self.megs, self.road.geomlist): 
                
                # refresh points for rotating star
                if(meg.body_type=='star'): 
                    meg.sim_relb = meg.relb[i]

                    if(meg.isrot and meg.deform_mode!='none'):
                        na, nb, nc, thm = histmeg.ra[i], histmeg.rb[i], histmeg.rc[i], histmeg.thm[i]
                        meg.refresh_mc_points(na, nb, thm)
                    else:
                        na, nb, nc, thm = histmeg.ra[i], histmeg.rb[i], histmeg.rc[i], histmeg.thm[i]

                    # print(np.max(meg.ran_x), na, np.max(meg.ran_y), nb)
                    # meg.bright = meg.relb*meg.quad_LD(np.sqrt(meg.ran_x**2/(na**2)+meg.ran_y**2/(nb**2)), *meg.lmb_val)

                    meg.sim_centre = histmeg.centre_traj[i]
                    meg.sim_Plcoords = histmeg.corner_traj[i]
                    meg.sim_ra, meg.sim_rb, meg.sim_rc, meg.sim_thm = histmeg.ra[i], histmeg.rb[i], histmeg.rc[i], histmeg.thm[i]

                else:
                    meg.sim_centre = histmeg.centre_traj[i]
                    meg.sim_Plcoords = histmeg.corner_traj[i]

            for meg in self.megs: 
                if(meg.body_type=='star'): 
                    totpoints = self.monte_carlo_multi(meg, np.array(self.megs)[meg.blocker_mask[i]])
                    phase_illum+=totpoints
            
            points_arr.append(phase_illum)
            # print(self.megs[1].blocker_mask[i])


        if(np.mean(points_arr)>0): self.lc = np.array(points_arr)/np.max(points_arr)
        else: self.lc = points_arr

        # print(points_arr)

        return(self.road, self.phase, self.lc)


