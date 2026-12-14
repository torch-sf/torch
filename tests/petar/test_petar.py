import argparse
from pathlib import Path
import re

import h5py
import matplotlib.pyplot as plt
import numpy as np

from amuse.units import units
from amuse.io import read_set_from_file
from amuse.ext.orbital_elements import get_orbital_elements_from_binary

import yt
# Avoid unnecessary yt output
yt.set_log_level(50)


class KeplerOrbit:
    """
    Analytical solution of kepler orbit
    """
    def __init__(self, a0 = 1 | units.au):
        
        self.a0 = a0

    def get_semimajor(self, time):
        """
        Return semimajor axis of Kepler orbit as function of time.
        
        Note: the semimajor axis is constant, so this function is effectively 
        used to create an array of size time.
        """
        return np.ones_like(time) * self.a0

    def get_energy(self, time):
        """
        Return orbital energy of Kepler orbit in units where G*m_1*m_2 = 1.0
        """
        energy = 1.0 / (2.0 * self.get_semimajor(time))
        return energy

class TorchNbody:
    """
    Used to load Torch simulation and test n-body dynamics.

    Initial attributes:
        datadir: simulation data directory
        tolerance: asserts agreement within this tolerance
        start_checks_time: first output to check
        star_files: amuse particle files
        number_checks: number of flash outputs to check
        star_files: list of amuse files that will be tested
        time: snapshot time of star files
        plot: create plots
        saveto: directory where plot files are save if created

    Public functions:
        measured: creates dictionary of test properties (simulation)
        expected: creates dictionary of expected test properties (analytical)
        assert_agreement: tests if measured agrees with expected
    """

    def __init__(self, datadir,  tolerance, number_checks = 30, start_checks_time=0 | units.kyr, plot=False):
        """
        Initialize class by loading data and calculating the properties that will be tested.

        Arguments:
            directory: simulation directory
            number_checks: number of outputs to check
            tolerance: asserts agreement within this tolerance
            plot: create plots, all=verbose, tests=show only tests
        """
        self.datadir = Path(datadir)
        self.tolerance = tolerance
        self.start_checks_time = start_checks_time
        self.star_files = sorted(self.datadir.glob("stars*.amuse"))[1:]
        
        if number_checks == 0:
            self.number_checks = len(self.star_files)
        elif number_checks > len(self.star_files):
            raise ValueError("Asked for more checks than output files.")
        else: 
            self.number_checks = number_checks
       
        # Select files to check.
        flash_files = sorted(self.datadir.glob("*_hdf5_plt_cnt_*"))[1:]
        self.star_files = [sfile for sfile,ffile in zip(self.star_files, flash_files)
            if self._get_time_flash(ffile) >= self.start_checks_time]
        # Rounds to nearest integer if len(files) indivisible by number_checks
        self.star_files = [self.star_files[i]
            for i in np.linspace(0, len(self.star_files) - 1, self.number_checks).round().astype(int)]
        
        self.time = self._get_time()

        self.plot = plot
        if self.plot:
            self.saveto = Path("./plots/")
            self.saveto.mkdir(exist_ok=True)
        
        if len(self.star_files) < 1:
            raise FileNotFoundError("At least one stellar snapshots are required.")
        
    def _get_time_flash(self, flash_file):
        """
        Get the timestamp from a flash output.

        Arguments:
            flash_file: flash output file to load
        """

        with h5py.File(flash_file, "r") as file:
            scalars = file["real scalars"][:]

        for args, val in zip(scalars["name"], scalars["value"]):
            if b'time' in args:
                time = val | units.s
                return time

    def _get_time(self):
        """
        Get star_file timestamps from correposnding from flash files
        """
        time = np.ones(len(self.star_files))*np.nan | units.Myr
        
        for i, sfile in enumerate(self.star_files):
            fnr = sfile.stem[-4:]
            ffile = list(self.datadir.glob(f"*_hdf5_plt_cnt_{fnr}"))
            if len(ffile) == 1:
                ffile = ffile[0]
            else:
                raise ValueError("Did not find single match: ", ffile)

            time[i] = self._get_time_flash(ffile)
        
        return time
    
    def measured(self):
        """
        Return dictionary with simulation properties to be tested.
        """
        raise NotImplementedError("Called placeholder function. Must be implemented when class is inherited.")

    def expected(self):
        """ 
        Return dictionary with properties that the meansured ones will be compared to.
        """
        raise NotImplementedError("Called placeholder function. Must be implemented when class is inherited.")

    def assert_agreement(self, measured, expected, name):
        """
        Assert agreement based on mean relative error and warn about outliers.

        Arguments:
            measured: measured quantity
            expected: expected quantity
            name: name of quantity
        """
        measured_values = np.atleast_1d(measured.value_in(expected.unit))
        expected_values = np.atleast_1d(expected.value_in(expected.unit))

        relative_error = np.abs(measured_values / expected_values - 1)

        mean_error = np.mean(relative_error)
        max_error = np.max(relative_error)

        print(f"{name}: mean relative error {mean_error*1e6:.3f} ppm, "
            f"maximum relative error {max_error*1e6:.3f} ppm")

        assert mean_error < self.tolerance, (
            f"{name}: mean relative error {mean_error*1e6:.3f} ppm"
            f"exceeds tolerance {self.tolerance*1e6:.3f} ppm")


class TorchBinary(TorchNbody):
    """
    Used to test binary orbits in Torch simulation. Inherits base structure of TorchNobdy

    Inherited attributes:
        datadir: simulation data directory
        tolerance: asserts agreement within this tolerance
        start_checks_time: first output to check
        star_files: amuse particle files
        number_checks: number of flash outputs to check
        star_files: list of amuse files that will be tested
        time: snapshot time of star files
        plot: create plots
        saveto: directory where plot files are save if created

    Additional attributes:
        kepler: KeplerOrbit object, analytical orbital properties

    Test functions
        orbit: asserts agreement for binary semi-major axis and orbital energy
    """

    def __init__(self, *args, **kwargs):
        """
        Inherited from TorchNbody and updated to calculate properties of binary in Torch simulation.

        Arguments:
            directory: simulation directory
            number_checks: number of outputs to check
            tolerance: asserts agreement within this tolerance
            plot: create plots, all=verbose, tests=show only tests
        """
        super().__init__(*args, **kwargs)
        
        self.kepler = KeplerOrbit(a0 = self._get_initial_semimajor() | units.au)
   

    def _get_initial_semimajor(self):
        """
        Read semi-major axis from filename.
        """
        a0 = int(re.search(r"(\d+)au", self.datadir.name).group(1))
        return a0

    def _get_binary_semimajor_axis_and_eccentricity(self):
        """ 
        Return semi-major axis and eccentricy for system in simulation
        with single binary.    
        """
        semimajor = np.ones(len(self.star_files))*np.nan | units.au
        ecc = np.ones(len(self.star_files))*np.nan
        for i, file in enumerate(self.star_files):
            stars = read_set_from_file(file)
            if len(stars) != 2:
                raise ValueError(f"File {file} does not include 2 stars")
            _, _, semimajor[i], ecc[i], _, _, _, _ = get_orbital_elements_from_binary(stars)
        return semimajor, ecc

    def _get_binary_energy(self):
        """
        Return orbital energy of binary system in units where G*m_1*m_2 = 1.0
        """

        if not hasattr(self, "semimajor"):
            self.semimajor, self.ecc = self._get_binary_semimajor_axis_and_eccentricity()
        
        energy = 1.0 / (2.0 * self.semimajor)
        return energy

    def measured(self):
        """
        Return dictionary with properties to be tested.
        """
        
        self.semimajor, self.ecc = self._get_binary_semimajor_axis_and_eccentricity()
        self.energy = self._get_binary_energy()
        
        return {"semi-major axis": self.semimajor,
                "orbital energy": self.energy
                }

    def expected(self):
        """
        Calculate analytical predictions at all snapshot times.

        Returns:
            Dictionary containing semi-major axis and orbital energy.
        """
        if not hasattr(self, "time"):
            self.time = self._get_time()

        return {"semi-major axis": self.kepler.get_semimajor(self.time),
                "orbital energy": self.kepler.get_energy(self.time)
                }

    def orbit(self, title = None, plotfile = None):
        """
        Tests the orbital properiter against analytical solution and create plots.

        Arguments:
            title: Adds provided title to plot.
            plotfile: Filename to save figure.
        """
        
        _measured = self.measured()
        _expected = self.expected()

        if self.plot:
            if plotfile is None:
                raise ValueError("Asked to save plots but no plotfile name was provided.")

            fig, axs = plt.subplots(ncols=1, nrows=2, sharex=True, figsize=(4,6))
            plt.subplots_adjust(hspace=0.02, wspace=0.02)
            for ax in axs:
                ax.tick_params(axis='both', labelsize=7)
            axs[-1].set_xlabel("Time [kyr]", fontsize=8)
            axs[0].set_ylabel("Semi-major axis [au]")
            axs[1].set_ylabel("Fractional energy error")

            if title is not None:
                axs[0].set_title(title)

            axs[0].plot(self.time.value_in(units.kyr), self.semimajor.value_in(units.au),
                        'ok', label='PeTar')
            axs[0].plot(self.time.value_in(units.kyr), self.kepler.get_semimajor(self.time).value_in(units.au),
                        '-k', label='Kepler orbit', alpha = 0.5)
            
            delta_e = abs((self.energy - self.kepler.get_energy(self.time)) / self.kepler.get_energy(self.time))
            axs[1].plot(self.time.value_in(units.kyr), delta_e, 'ok')

            axs[0].legend(loc='best', frameon=False)
            plt.savefig(self.saveto / plotfile, bbox_inches="tight")
            plt.close(fig)

        for quantity in ("semi-major axis", "orbital energy"):
            self.assert_agreement(_measured[quantity], _expected[quantity], quantity)


class TorchCluster(TorchNbody):
    """
    Used to test Torch cluster simulation. Inherits base structure of TorchNobdy

    Inherited attributes:
        datadir: simulation data directory
        tolerance: asserts agreement within this tolerance
        start_checks_time: first output to check
        star_files: amuse particle files
        number_checks: number of flash outputs to check
        star_files: list of amuse files that will be tested
        time: snapshot time of star files
        plot: create plots
        saveto: directory where plot files are save if created

    Test functions:
        energy_conservation: asserts if orbital energy is conserved

    Other functions:
        plot_trajectories: plots x-y trajectories of stars in simulations
    """

    def __init__(self, *args, **kwargs):
        """
        Inherited from TorchNbody and updated to calculate properties of binary in Torch simulation.

        Arguments:
            directory: simulation directory
            number_checks: number of outputs to check
            tolerance: asserts agreement within this tolerance
            plot: create plots, all=verbose, tests=show only tests
        """
        super().__init__(*args, **kwargs)

    def _get_energy(self):
        """
        Returns the total, kinetic and potential energy of the stars.
        Note that this ignores the gas.
        """
        Ekin = np.ones(len(self.star_files))*np.nan | units.erg
        Epot = np.ones(len(self.star_files))*np.nan | units.erg

        for i, sfile in enumerate(self.star_files):

            stars = read_set_from_file(sfile)

            Ekin[i] = stars.kinetic_energy()
            Epot[i] = stars.potential_energy()

        Etot = Ekin + Epot

        return Etot, Ekin, Epot

    def measured(self):
        """
        Return dictionary with properties to be tested.
        """
        
        self.Etot, self.Ekin, self.Epot = self._get_energy()
        
        return {"total energy": self.Etot
                }

    def expected(self):
        """
        Calculate analytical predictions at all snapshot times.

        Returns:
            Dictionary containing semi-major axis and orbital energy.
        """
        if not hasattr(self, "Etot"):
            self.Etot, self.Ekin, self.Epot = self._get_energy()

        return {"total energy": np.ones(len(self.star_files))*self.Etot[0]
                }

    def energy_conservation(self):
        """
        Asserts whether total stellar energy is conserved in the simulation.
        """
        
        _measured = self.measured()
        _expected = self.expected()
        
        if self.plot:
            fig = plt.figure()
            plt.xlabel("Time [kyr]", fontsize=8)
            plt.ylabel(r"Total energy [$E_0$]")
            #plt.yscale('log')
            
            plt.plot(self.time.value_in(units.kyr), self.Etot / self.Etot[0], '-r')
            plt.axhline(1, linestyle='--', color='k', alpha=0.4)
            
            plt.savefig(self.saveto / 'cluster_energy.png', bbox_inches="tight")
            plt.close(fig)

        for quantity in ("total energy",):
            self.assert_agreement(_measured[quantity], _expected[quantity], quantity)
    
    def plot_trajectories(self, 
            xlim = [-9.9, 9.9],
            ylim = [-9.9, 9.9],
            extent = [-10, 10, -10, 10],
            vmin = -2.0,
            vmax = 1.0):
        """
        Creates plot of trajectories.

        Arguments
            xlim, ylim: axis limits in pc
            extent: simulation domain in pc
            vmin, vmax: axis limits for background gas density Msun/pc**2
        """

        def _get_frame(ds, quantity, unit, width=(1.0, "unitary"), res=[256, 256]):
            """ Helper function to create slice plot. """
            pr = ds.proj(("gas", "density"), 'z')
            frb = pr.to_frb(width, res)
            if unit == 'None':
                return np.array(frb[quantity])
            else:
                return np.array(frb[quantity].to(unit))

        fig = plt.figure(figsize=(4.2, 3.6))
        plt.xlabel('x [pc]', fontsize=11)
        plt.ylabel('y [pc]', fontsize=11)
        plt.xlim(*xlim)
        plt.ylim(*ylim)
        plt.gca().set_aspect('equal')
        plt.gca().label_outer()

        flash_file = sorted(self.datadir.glob("*_hdf5_plt_cnt_*"))[-1]
        ds = yt.load(flash_file)
        dens = _get_frame(ds, 'density', 'Msun/pc**2')
        im = plt.imshow(np.log10(dens), cmap='viridis', extent=extent, origin='lower')
        
        trajectories = {}
        for sfile in self.star_files:
            
            stars = read_set_from_file(sfile)
            if len(stars) < 1:
                continue

            x = stars.x.value_in(units.pc)
            y = stars.y.value_in(units.pc)
            for tag, xi, yi in zip(stars.tag, x, y):

                if tag not in trajectories:
                    trajectories[tag] = {"x": [], "y": []}

                trajectories[tag]["x"].append(xi)
                trajectories[tag]["y"].append(yi)
       
        # Plot trajectories and mark last saved positions
        for tag, trajectory in trajectories.items():
            plt.plot(trajectory["x"], trajectory["y"], "-k", lw=0.4)
        plt.scatter(x, y, s=5, marker='*', c='k')
        
        plt.text(0.04, 0.96, "N-body test", transform=plt.gca().transAxes, 
                 va='top', ha='left', fontsize=7.5,
                 color='black', fontweight='bold')
        plt.text(0.95, 0.95, f"{ds.current_time.in_units('kyr').value:.2f} kyr", 
                 transform=plt.gca().transAxes, 
                 va='top', ha='right', 
                 fontsize=9)
        plt.text(0.95, 0.05, r"$\Delta x=$" + f"{ds.index.get_smallest_dx().to("pc").value:.2f} pc", 
                 transform=plt.gca().transAxes, 
                 va='bottom', ha='right', 
                 fontsize=9)
        plt.savefig(self.saveto / f'cluster_trajectories.png', dpi=240, bbox_inches="tight")
        plt.close(fig)
    

class TestPetarBinaries:

    datadir_1au = './data_binary1au/'
    datadir_55au = './data_binary55au/'
    datadir_600au = './data_binary600au/'
    datadir_cluster = './data_cluster/'
    tolerance = 0.01

    @classmethod
    def setup_class(cls):
        cls.binary1au = TorchBinary(cls.datadir_1au, cls.tolerance)
        cls.binary55au = TorchBinary(cls.datadir_55au, cls.tolerance)
        cls.binary600au = TorchBinary(cls.datadir_600au, cls.tolerance)
        cls.cluster = TorchCluster(cls.datadir_cluster, cls.tolerance)

    def test_binary_1au_orbit(self):
        self.binary1au.orbit()
    
    def test_binary_55au_orbit(self):
        self.binary1au.orbit()
    
    def test_binary_600au_orbit(self):
        self.binary1au.orbit()

    def test_cluster_energy_conservation(self):
        self.cluster.energy_conservation()

if __name__ == "__main__":
    
    parser = argparse.ArgumentParser(description="Test Torch petar gravity solver.")

    parser.add_argument("directory", 
        type=Path, 
        help="Simulation directory")

    parser.add_argument("--number_checks",
        type=int,
        default=30,
        help="Number of outputs to check")

    parser.add_argument("--start_checks",
        type=float,
        default=0,
        help="Time to start checks in kyr")

    parser.add_argument("--tolerance",
        type=float,
        default=0.25,
        help="Relative tolerance (default: 0.4)")

    parser.add_argument("--plot",
        action="store_true",
        help="Plot tests (tests) or plot everything (all)")

    args = parser.parse_args()
    binary1au = TorchBinary(args.directory/'data_binary1au', args.tolerance, number_checks=args.number_checks, start_checks_time=args.start_checks | units.kyr, plot=args.plot)
    binary55au = TorchBinary(args.directory/'data_binary55au', args.tolerance, number_checks=args.number_checks, start_checks_time=args.start_checks | units.kyr, plot=args.plot)
    binary600au = TorchBinary(args.directory/'data_binary600au', args.tolerance, number_checks=args.number_checks, start_checks_time=args.start_checks | units.kyr, plot=args.plot)
    cluster = TorchCluster(args.directory/'data_cluster', args.tolerance, number_checks=args.number_checks, start_checks_time=args.start_checks | units.kyr, plot=args.plot)
    labels = ['Slow-down algorithmic regularization', 'Direct N-body', 'Changeover region N-body/tree', '1000 body cluster']
    filenames = ['binary1au.png', 'binary55au.png', 'binary600au.png', None]

    # Tests
    tests = [
        binary1au.orbit,
        binary55au.orbit,
        binary600au.orbit,
        cluster.energy_conservation]
    
    for test, label, filename in zip(tests, labels, filenames):
        try:
            if filename is not None:
                test(title = label, plotfile = filename)
            else:
                test()
            print(f"PASSED: {label}: {test.__name__}")
        except AssertionError as e:
            print(f"FAILED: {label}: {test.__name__}: {e}")
