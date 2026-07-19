import numpy as np
from h5py import File


class GeomPath:

    def __init__(self):
        self.edge_3d = []
        self.centre_traj = []
        self.corner_traj = []

        self.ra = []
        self.rb = []
        self.rc = []
        self.thm = []

        self.relb = 0 

        # one time values to be entered at set up
        self.threeD = False
        self.body_type = ""
        self.rorb = 0
        self.o_vel = 1
        self.incl = 0
        self.bb_rad = 0

        # extra for illuminated stuff, only if animated is true
        self.MCP_Xtraj = []
        self.MCP_Ytraj = []

    def set_history(self, body_type, threeD, orb, o_vel, incl):
        self.threeD = threeD
        self.rorb = orb
        self.o_vel = o_vel
        self.incl = incl
        self.body_type = body_type

    def add_frame_object_arb(self, centre, corner, bright, threeD, edge=np.nan):
        if(threeD): self.edge_3d.append(edge)
        self.centre_traj.append(centre)
        self.corner_traj.append(corner)
        self.relb = bright

    def add_frame_object_ell(self, centre, corner, ra, rb, rc, thm, bright):
        self.centre_traj.append(centre)
        self.corner_traj.append(corner)
        self.ra.append(ra)
        self.rb.append(rb)
        self.rc.append(rc)
        self.thm.append(thm)
        self.relb = bright

    def generate_bb(self):
        if(self.body_type=="megastructure"): 
            bbarr =[]
            for el in self.corner_traj:
                bbarr.append(np.max(np.sqrt(np.sum(el**2, axis=1))))

            carr = np.sqrt(np.sum(np.array(self.centre_traj)**2, axis=1))
            
            self.bb_rad = np.max(bbarr-carr)

        elif(self.body_type=="star" or self.body_type=="planet"):
            self.bb_rad = np.max([self.ra, self.rb, self.rc])

    def save_history(self, num, hf, random):
        # set corner traj length ....
        mxl = max([len(el) for el in self.corner_traj])
        corners =[]
       
        # homogenising corners for 3d subshape
        for el in self.corner_traj:
            if(len(el)<mxl): 
                nan_array = np.array([[np.nan, np.nan, np.nan] for i in range(mxl-len(el))])
                oparray = np.concatenate((el, nan_array), axis=0)
            else:
                oparray = el
            corners.append(oparray)

        if(self.threeD): hf.create_dataset('edge_3d_'+str(num), np.array(self.edge_3d).shape, dtype=np.float32, data=self.edge_3d)
        hf.create_dataset('centre_traj_'+str(num), np.array(self.centre_traj).shape, dtype=np.float32, data=self.centre_traj)
        hf.create_dataset('corner_traj_'+str(num), np.array(corners).shape, dtype=np.float32, data=corners)
        hf.attrs['relb_'+str(num)] = self.body_type
        hf.attrs['body_type_'+str(num)] = self.rorb
        hf.attrs['o_vel_'+str(num)] = self.o_vel
        hf.attrs['incl_'+str(num)] = self.incl
        hf.attrs['bb_rad_'+str(num)] = self.bb_rad
        hf.attrs['threeD_'+str(num)] = self.threeD

        if(self.body_type=="star" or self.body_type=="planet"):
            hf.create_dataset('ra_'+str(num), np.array(self.ra).shape, dtype=np.float32, data=self.ra)
            hf.create_dataset('rb_'+str(num), np.array(self.rb).shape, dtype=np.float32, data=self.rb)
            hf.create_dataset('rc_'+str(num), np.array(self.rc).shape, dtype=np.float32, data=self.rc)
            hf.create_dataset('thm_'+str(num), np.array(self.thm).shape, dtype=np.float32, data=self.thm)

        if(random==True):
            hf.create_dataset('MCP_xtraj_'+str(num), np.array(self.MCP_Xtraj).shape, dtype=np.float32, data=self.MCP_Xtraj)
            hf.create_dataset('MCP_ytraj_'+str(num), np.array(self.MCP_Ytraj).shape, dtype=np.float32, data=self.MCP_Ytraj)

    def load_from_history(self, num, hf, loadrandom):
        self.relb = hf.attrs['incl_'+str(num)]
        self.body_type = hf.attrs['body_type_'+str(num)]
        self.o_vel = hf.attrs['o_vel_'+str(num)]
        self.incl = hf.attrs['incl_'+str(num)]
        self.bb_rad = hf.attrs['bb_rad_'+str(num)]
        self.threeD = hf.attrs['threeD_'+str(num)]

        if(self.threeD): self.edge_3d = list(hf['edge_3d_'+str(num)])
        self.centre_traj = list(hf['centre_traj_'+str(num)])
        self.corner_traj = list(hf['corner_traj_'+str(num)])

        if(self.body_type=="star" or self.body_type=="planet"):
            self.ra = list(hf['ra_'+str(num)])
            self.rb = list(hf['rb_'+str(num)])
            self.rc = list(hf['rc_'+str(num)])
            self.thm = list(hf['thm_'+str(num)])
        
        if(loadrandom):
            self.MCP_Xtraj = list(hf['MCP_xtraj_'+str(num)])
            self.MCP_Ytraj = list(hf['MCP_ytraj_'+str(num)])

class Path:
    
    def __init__(self, numgeom=1):
        """ This is the history variable for the Simulator object. 
        To save the history use function save_history(). Thereafter the load_from_history()
        function can be used to load a saved hsitory from a .hdf5 file.

        :param numgeom: The number of component objects in the simulation.        
        """

        self.numgeom = numgeom
        self.geomlist = [GeomPath() for _ in range(numgeom)]

        self.ph = []
        self.lc = []

    def set_history(self, allmegs):        
        for meg, listel in zip(allmegs, self.geomlist):
            if(meg.body_type == 'megastructure'):
                listel.set_history(meg.body_type, meg.threeD, meg.Rorbit, meg.o_vel, meg.incl)
            else: 
                listel.set_history(meg.body_type, False, meg.Rorbit, meg.o_vel, meg.incl)

    def add_frame_for_geom(self, meg, megnum):
        if(meg.body_type=='megastructure'):
            if(meg.threeD):
                edge = meg.Plcoords_3D_edge(meg.sim_Plcoords_3D_corner)
                self.geomlist[megnum].add_frame_object_arb(meg.sim_centre, meg.sim_Plcoords, 0, True, edge)
            else: self.geomlist[megnum].add_frame_object_arb(meg.sim_centre, meg.sim_Plcoords, 0, False)

        elif(meg.body_type=='planet'):
            self.geomlist[megnum].add_frame_object_ell(meg.sim_centre, meg.sim_Plcoords, meg.sim_ra, meg.sim_rb, meg.sim_rc, meg.sim_thm, 0)

        elif(meg.body_type=='star'):
            self.geomlist[megnum].add_frame_object_ell(meg.sim_centre, meg.sim_Plcoords, meg.sim_ra, meg.sim_rb, meg.sim_rc, meg.sim_thm, meg.relb)


    def save_history(self, filename, frm=[], lc=[], random=False):
        """ Save the history variable as an hdf5 file. 
        
        :param filename: name of the saved file (without the .hdf5 extension)
        :param frm: the phase of the resulting transit lightcurve
        :param lc: the normalized flux of the resulting transit lightcurve
        :param random: if True, save the random generated points for each frame of simulation. (Note: Depending on 
        the number of MC points this can be memory heavy, so use with caution.)
        """

        hf = File(filename+'.hdf5', 'w')        
        hf.attrs['numobj'] = self.numgeom

        if(len(frm)!=0): hf.create_dataset('frm', len(frm), dtype=np.float32, data=frm)
        if(len(lc)!=0): hf.create_dataset('lc', len(lc), dtype=np.float32, data=lc)

        for i in range(self.numgeom): self.geomlist[i].save_history(i, hf, random)
        hf.close()

    def load_from_history(self, filename, loadlc = False, loadrandom=False):
        """ Load a saved history variable (saved using save_history)

        :param filename: path of history variable
        :param loadlc: if True, load the lightcurve
        :param loadrandom: if True, load the randomly generated points
        
        """
        hf = File(filename+'.hdf5', 'r')
        # self.MCP_x_traj = hf['MCP_x_traj']
        # self.MCP_y_traj = hf['MCP_y_traj']

        self.numgeom = hf.attrs['numobj']

        if(loadlc):
            self.frm = list(hf['frm'])
            self.lc = list(hf['lc'])

        self.meglist = [GeomPath() for _ in range(self.numgeom)]
        for i in range(self.numgeom): self.meglist[i].load_from_history(i, hf, loadrandom)
        hf.close()

