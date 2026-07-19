
# This is the setup file for the c++ wrapper environment. Do not alter unless you are the developer

from distutils.core import setup, Extension
example_module = Extension('_inout',
   sources=['inout_wrap.cxx', 'inout.cpp'],
)
setup (name = 'inout',
   version = '0.1',
   author = "SWIG Docs",
   description = """Simple swig example from docs""",
   ext_modules = [example_module],
   py_modules = ["inout"],
)