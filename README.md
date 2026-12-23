# AMIGA - A Magnetic Isogeometric Analysis Framework for Electric Machines
Welcome to AMIGA my friend! AMIGA is A Magnetic Isogeometric Analysis (AMIGA) Framework for Electric Motor Design, written in **Matlab**. The software has been created with the  the aim of advancing and promoting novel modeling, simulation, and optimization techniques in the context of electric machines. 


## Features
- Simulate 2D models with **Isogeometric Analysis** or triangular **Finite Elements**
    - Many predefined parametric IGA models for various machine models (PMSMs, IMs, SynRMs, etc.)
    - Import FEM meshes from [GMSH](https://gmsh.info/) or [FEMM](https://www.femm.info/wiki/HomePage)
- Simulation of **electric networks** with
    - Modified Nodal Analysis (MNA)
    - Modified Loop Analysis (MLA)
    - Magnetic Oriented Nodal Analysis (MONA)
- Arbitrary **field-circuit coupling** with
    - stranded conductors
    - solid conductors
- Non-conforming **rotor-stator coupling** for rotating machines
- General implementation of **static**, **transient** and **harmonic** solvers
- Very **modular** structure and **intuitive** naming

## Installation
AMIGA requires MATLAB 2022b or later. Additionally, you need
- the **curve fitting toolbox** for nonlinear material models
- the **optimization toolbox** for gradient-based optimization

All other dependencies are automatically downloaded when cloning **recursively** with
```
git clone --recurse-submodules git@github.com:MichaelWiesheu/AMIGA.git
```
If you already cloned but forgot the recursive call, you can use
```
git submodule init 
git submodule update
```
to manually update the submodules. If you download manually instead, you also need to download the dependencies manually and put them in the submodules folder. These are
- [The NURBS package](https://octave.sourceforge.io/nurbs/) for creating and simulating IGA machine models
- [GeoPDEs](https://github.com/rafavzqz/geopdes) for simulating IGA machine models
- [FEMM](https://github.com/cenit/FEMM) for the materials library
- [Tensor Toolbox](https://github.com/andrewssobral/tensor_toolbox) for certain second-order optimization features

## Getting Started
Check out the examples folder, choose anything that catches your interest and press run! In particular there are examples for 
- Electric circuits
- (Electro-)Magnets
- Transformers
- Permanent Magnet Synchronous Machines (PMSMs)
- Induction Machines (IMs)
- Gradient-based parameter and shape optimization

Each example resets the workspace and path. Therefore, **the example files are expected to be run from the folder they are located in!** 

## Miscellaneous
Unfortunately, the code is not compatible with Octave. The main reason is that AMIGA often uses the arguments structure for automatic input validation and auto-suggestions, which is not featured by Octave.

## Author
Michael Wiesheu with certain features created in collaboration. So far, 99% of this code has been created using natural intelligence. AI has assisted in generic tasks such as importing material/mesh data.

## Acknowledgment
This code has been created as part of the [CREATOR](https://arxiv.org/abs/2606.16653) project.

## License
GNU General Public License v3.0 or later. See [COPYING](COPYING) to see the full text.

## Open Tasks / Next Steps
- [ ] [Include 2x synchronous reluctance machine examples]
- [ ] [Include 2x additional optimization examples]
- [ ] [Evaluation Points for triangular FEM]
- [ ] [thermal + mechanical FEM]

Nice to have
- [ ] [implement paraview export for plot tool]
- [ ] [circuits: import spice files]
- [ ] [circuit transistor model]
