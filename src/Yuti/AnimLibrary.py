

import matplotlib.pyplot as plt
from matplotlib import colors as clr
import matplotlib.animation as animation
import numpy as np

def plot_sketch(road, lc, phase, frm_ind=None):
    fig, ax = plt.subplots(2, 1, height_ratios=(2,1), figsize=(5, 7))

    if(frm_ind==None): frm_ind = int(len(phase)/2)
    starcolors = clr.LinearSegmentedColormap.from_list("stcl", ((0, "#bd3039"),(0.5, "orange"),(1, "#ffda03")))

    ax[0].spines['left'].set_linewidth(2)
    ax[0].spines['right'].set_linewidth(2)
    ax[0].spines['top'].set_linewidth(2)
    ax[0].spines['bottom'].set_linewidth(2)
    ax[0].set_aspect(1)

    ax[1].set_ylabel('Flux', fontsize=11)
    ax[1].set_xlabel('Phase($\pi$)', fontsize=11)
    ax[1].tick_params(labelsize=11)

    ax[1].spines['left'].set_linewidth(2)
    ax[1].spines['right'].set_linewidth(2)
    ax[1].spines['top'].set_linewidth(2)
    ax[1].spines['bottom'].set_linewidth(2)

    ax[0].tick_params(left = False, right = False , labelleft = False ,labelbottom = False, bottom = False)

    #limits
    temp=[]
    for el in road.geomlist:
            temp.append(np.max(np.abs(np.concatenate([pt[:,0] for pt in el.corner_traj]))))
            # temp = np.concatenate((temp, np.array(el.corner_traj)[:,:,0].reshape(-1)))
    maxorb = max(temp)
    ax[0].set_xlim(-maxorb*1.2,maxorb*1.2)
    ax[0].set_ylim(-maxorb*1.2,maxorb*1.2)

    ax[1].set_xlim(min(phase)/np.pi,max(phase)/np.pi)
    ax[1].set_ylim(min(lc[1:])*0.995,max(lc[1:])*1.005)

    #plots

    zpl=[0 if np.all(el.corner_traj[frm_ind][:,2]<0) else 2 for el in road.geomlist]

    for obj,z in zip(road.geomlist,zpl):
            # self.ax1.plot(np.array(obj.centre_traj)[:,0],np.array(obj.centre_traj)[:,1], 'k--', zorder=0)
            corner =  np.array(obj.corner_traj[frm_ind])
            if(np.mean(obj.relb)>0): ax[0].fill(corner[:,0], corner[:,1], zorder=z, color=starcolors(obj.relb[frm_ind]), alpha=0.8)
            else: ax[0].fill(corner[:,0], corner[:,1], zorder=z, color='gray', alpha=0.8)

            if(obj.threeD):
                for edge in obj.edge_3d[frm_ind]: 
                    ax[0].plot(edge[ :, 0], edge[:, 1], color='black', zorder=z, lw=0.5)


    ax[1].plot(phase/np.pi, lc, color='red', lw=2)
    fig.tight_layout()
    return(fig, ax)


class Transit_Animate:
    def __init__(self, road, lc, phase):
        """ Transit_Animate Module

        This creates a small animation of the simulated transit for visualization purposes.
        To generate the animation, run the function go().

        :param road: the history variable of the simulation
        :param megs: all the megastructure objects created in the simulation
        :param lc: the lightcurve obtained from simulated transit
        :param phase: phase values of simulated transit along x

        **NOTICE**
        The animation function does not accurately depict objects with varying transparency. Any 
        such objects are rendered completely opaque in the .gif file. The lightcurve is not affected.
        """
        
        # input parameters
        self.allhist = road
        self.lc = lc
        self.phase = phase

        # plot layout
        plt.rcParams["font.family"] = "serif"
        self.fig = plt.figure(figsize=(7, 10))

        self.ax1 = plt.subplot2grid((3, 1), (0, 0), rowspan=2)
        self.ax2 = plt.subplot2grid((3, 1), (2, 0), rowspan=1)
        
        # animated artists
        self.fill_planet_art = []
        self.lightcurve_art = []
        self.points_in_art = 0
        self.points_out_art = 0
        self.star_fill_art = 0

        # colorbars
        self.starcolors = clr.LinearSegmentedColormap.from_list("stcl", ((0, "#bd3039"),(0.5, "orange"),(1, "#ffda03")))

        plt.subplots_adjust(top=0.95, bottom=0.1, hspace=0.01)

        self.edge_plot_art = [[] for _ in self.allhist.geomlist] 

        #others
        self.maxorb = 0
        self.th = np.linspace(0,2*np.pi, 200)

    def set_layout(self):
        # plot layout
        # self.ax1.set_title('Transit Simulations', fontsize=13)

        # self.ax1.set_anchor('W')
        self.ax1.tick_params(left = False, right = False , labelleft = False ,labelbottom = False, bottom = False)
        # self.ax1.spines['top'].set_visible(False)
        # self.ax1.spines['right'].set_visible(False)
        # self.ax1.spines['bottom'].set_visible(False)
        # self.ax1.spines['left'].set_visible(False)
        self.ax1.spines['left'].set_linewidth(2)
        self.ax1.spines['right'].set_linewidth(2)
        self.ax1.spines['top'].set_linewidth(2)
        self.ax1.spines['bottom'].set_linewidth(2)
        self.ax1.set_aspect(1)

        self.ax2.set_ylabel('Flux', fontsize=12)
        self.ax2.set_xlabel('Phase($\pi$)', fontsize=12)
        self.ax2.tick_params(labelsize=12)

        self.ax2.spines['left'].set_linewidth(2)
        self.ax2.spines['right'].set_linewidth(2)
        self.ax2.spines['top'].set_linewidth(2)
        self.ax2.spines['bottom'].set_linewidth(2)
        
        self.ax2.set_xlim(min(self.phase)/np.pi,max(self.phase)/np.pi)
        self.ax2.set_ylim(min(self.lc[1:])*0.995,max(self.lc[1:])*1.005)

    def set_animation_limits(self):
        # axis 1 animation limits
        temp=[]
        for el in self.allhist.geomlist:
            temp.append(np.max(np.abs(np.concatenate([pt[:,0] for pt in el.corner_traj]))))
            # temp = np.concatenate((temp, np.array(el.corner_traj)[:,:,0].reshape(-1)))
        self.maxorb = max(temp)
        self.ax1.set_xlim(-self.maxorb*1.2,self.maxorb*1.2)
        self.ax1.set_ylim(-self.maxorb*1.2,self.maxorb*1.2)

    def init_frame(self):
        self.set_layout()
        self.set_animation_limits()

        # initialize artists 
        zst=1
        zpl=[0 if np.all(el.corner_traj[0][:,2]<0) else 2 for el in self.allhist.geomlist]

        for obj,z,art in zip(self.allhist.geomlist,zpl, self.edge_plot_art):
            # self.ax1.plot(np.array(obj.centre_traj)[:,0],np.array(obj.centre_traj)[:,1], 'k--', zorder=0)
            obj.corner_traj[0] = np.array(obj.corner_traj[0])
            if(np.mean(obj.relb)>0): p = self.ax1.fill(obj.corner_traj[0][:,0],obj.corner_traj[0][:,1], zorder=z, color=self.starcolors(obj.relb[0]), alpha=0.8)
            else: p = self.ax1.fill(obj.corner_traj[0][:,0],obj.corner_traj[0][:,1], zorder=z, color='gray', alpha=0.8)
            self.fill_planet_art.append(p)

            if(obj.threeD):
                for edge in obj.edge_3d[0]: 
                    art.append(self.ax1.plot(edge[ :, 0], edge[:, 1], color='black', zorder=z, lw=0.5))


        self.lightcurve_art = self.ax2.plot(self.phase[0]/np.pi, self.lc[0], color='red', lw=3)

        # self.points_in_art = self.ax1.plot(self.allhist.MCP_x_traj[0], self.allhist.MCP_y_traj[0], zorder=1, lw=0, marker='.', markersize=0.5, color='#ffae42')

        return (self.fill_planet_art, self.lightcurve_art),

    def update(self,frame):

        zpl=[0 if np.all(el.corner_traj[frame][:,2]<0) else 2 for el in self.allhist.geomlist]
        
        for obj,z,fill,art in zip(self.allhist.geomlist, zpl, self.fill_planet_art, self.edge_plot_art):
            fill[0].set_xy(obj.corner_traj[frame][:,:2])
            fill[0].set(zorder = z)
            if(obj.threeD):
                for edge,a in zip(obj.edge_3d[frame],art): 
                    a[0].set_data(edge[ :, 0], edge[ :, 1])
                    a[0].set(zorder=z)
            if(np.mean(obj.relb)>0): 
                fill[0].set(color= self.starcolors(obj.relb[frame]))


        self.lightcurve_art[0].set_data(self.phase[:frame]/np.pi, self.lc[:frame])   
        # self.points_in_art[0].set_data(self.allhist.MCP_x_traj[frame], self.allhist.MCP_y_traj[frame])

        return (self.fill_planet_art, self.lightcurve_art),

    def go(self, mult_fac=1, ifsave=False,filepath="", fps=30):
        """ This function generates the animation.

            :param mult_fac: In case the animation needs to be run faster, this parameter uses every nth
                             frame to generate the animation
            :param ifsave: Boolean value stating whether or not the animation is to be saved as a gif
            :param filepath: The path and name of the gif
            :param fps: Frames per second for the gif. passed to the animation.PillowWriter function.
        """

        ani = animation.FuncAnimation(self.fig, self.update, frames=np.arange(1,len(self.phase), mult_fac), interval=1,init_func=self.init_frame)
        if(ifsave):
            print('save here: ', filepath)
            writergif = animation.PillowWriter(fps=fps) 
            ani.save(filepath, writer=writergif)
            # plt.show()
            return(ani)
        else: 
            return(ani)