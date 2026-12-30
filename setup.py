from setuptools import Extension, setup

setup(ext_modules=[
    Extension(f"leafcutter2.{name}", [f"src/leafcutter2/{name}.c"])
    for name in ("_kernels", "_matrix")
])
