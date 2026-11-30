import os
from conan import ConanFile
from conan.tools.cmake import CMakeToolchain, CMakeDeps, CMake

class Moab(ConanFile):
    version = "5.7.0"

    name = "moab"
    license = "LGPL-3.0/BSD"
    author = "moab-dev@anl.gov"
    url = "https://bitbucket.org/fathomteam/moab/src/master/"
    description = "MOAB: Mesh-Oriented datABase"
    settings = "os", "compiler", "build_type", "arch"
    options = {"shared": [True, False], "fPIC": [True, False], "plugin": [True, False], "hdf5": [True, False], "parallel": [True, False]}
    default_options = {"shared": True, "fPIC": True, "plugin": False, "hdf5": True, "parallel": False}
#    generators = "CMakeToolchain", "CMakeDeps"

    exports_sources = "*", "!build/*"

    def config_options(self):
        if self.settings.os == "Windows":
            del self.options.fPIC

    def requirements(self):
        self.requires("eigen/3.4.0")
        if self.options.hdf5:
            self.requires("hdf5/1.14.5", options={"shared": True})
        if self.options.parallel:
            self.requires("openmpi/4.1.0")
        self.requires("zlib/1.3.1")
        self.requires("libcurl/8.10.1")

    def layout(self):
        # We make the assumption that if the compiler is msvc the
        # CMake generator is multi-config
        multi = True if self.settings.get_safe("compiler") == "msvc" else False
        if multi:
            self.folders.generators = os.path.join("build", "generators")
            self.folders.build = "build"
        else:
            if self.settings.build_type == "Debug":
                self.folders.generators = os.path.join("dbg", "cmake")
                self.folders.build = "dbg"
            else:
                self.folders.generators = os.path.join("opt", "cmake")
                self.folders.build = "opt"

    def generate(self):
        tc = CMakeToolchain(self)
        tc.variables["ENABLE_FORTRAN"] = False
        if self.options.hdf5:
            tc.variables["ENABLE_HDF5"] = True
        if self.options.parallel:
            tc.variables["ENABLE_MPI"] = True
        tc.variables["ENABLE_ZLIB"] = True
        tc.variables["ENABLE_EIGEN"] = True
        tc.variables["ENABLE_BLASLAPACK"] = False
        tc.generate()
        tc2 = CMakeDeps(self)
        tc2.generate()

    def build(self):
        cmake = CMake(self)
        cmake.configure()
        cmake.build()

    def package(self):
        cmake = CMake(self)
        cmake.install()

    def package_info(self):
        self.cpp_info.libs = ["MOAB"]
        # Match the names MOAB's own install uses: find_package(MOAB) and MOAB::MOAB, MOAB.pc.
        self.cpp_info.set_property("cmake_file_name", "MOAB")
        self.cpp_info.set_property("cmake_target_name", "MOAB::MOAB")
        self.cpp_info.set_property("pkg_config_name", "MOAB")
        # The MOAB tools (mbconvert, mbsize, ...) are on PATH in the run environment.
        self.runenv_info.prepend_path("PATH", os.path.join(self.package_folder, "bin"))
