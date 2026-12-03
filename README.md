**Important**: The Intel ifx compiler is not able to produce correct
executables for Quantum Package. Please use ifort as long as you can, and
consider switching to gfortran in the long term.

---


# Quantum Package 3.0

<!--- img src="https://raw.githubusercontent.com/QuantumPackage/qp2/master/data/qp2.png" width="250" --->
<img src="https://trex-coe.eu/sites/default/files/styles/responsive_no_crop/public/2021-12/Risorsa%2014_0.png"  width="250">


[![DOI](https://zenodo.org/badge/167513335.svg)](https://zenodo.org/badge/latestdoi/167513335)



[*Quantum package 2.0: an open-source determinant-driven suite of programs*](https://pubs.acs.org/doi/10.1021/acs.jctc.9b00176)\
Y. Garniron, K. Gasperich, T. Applencourt, A. Benali, A. Ferté, J. Paquier, B. Pradines, R. Assaraf, P. Reinhardt, J. Toulouse, P. Barbaresco, N. Renon, G. David, J. P. Malrieu, M. Véril, M. Caffarel, P. F. Loos, E. Giner and A. Scemama\
[J. Chem. Theory Comput. 2019, 15, 6, 3591-3609](https://doi.org/10.1021/acs.jctc.9b00176)\
https://arxiv.org/abs/1902.08154

```
@article{doi:10.1021/acs.jctc.9b00176,
  author = {Garniron, Yann and Applencourt, Thomas and Gasperich, Kevin and Benali, Anouar and Ferté, Anthony and Paquier, Julien and Pradines, Barthélémy and Assaraf, Roland and Reinhardt, Peter and Toulouse, Julien and Barbaresco, Pierrette and Renon, Nicolas and David, Grégoire and Malrieu, Jean-Paul and Véril, Mickaël and Caffarel, Michel and Loos, Pierre-François and Giner, Emmanuel and Scemama, Anthony},
  title = {Quantum Package 2.0: An Open-Source Determinant-Driven Suite of Programs},
  journal = {Journal of Chemical Theory and Computation},
  volume = {15},
  number = {6},
  pages = {3591-3609},
  year = {2019},
  doi = {10.1021/acs.jctc.9b00176},
  note ={PMID: 31082265},
  URL = { https://doi.org/10.1021/acs.jctc.9b00176 },
  eprint = { https://doi.org/10.1021/acs.jctc.9b00176 }
}
```

Many implementation details can be found in the [PhD thesis of Yann Garniron](https://theses.hal.science/tel-02089570/file/2018TOU30229a.pdf):
```
@phdthesis{garniron_2018,
	author = {Garniron, Yann},
	title = {{Development and parallel implementation of selected configuration interaction methods}},
	year = {2018},
	month = dec,
	address = {Toulouse, France},
	school = {Universit{\'{e}} Paul Sabatier - Toulouse III},
	url = { https://theses.hal.science/tel-02089570 }
}
```

Using an AI agent? Start at `ai/README.md` (skills, documentation search, contribution rules).

# Getting started

* [Visit the web site](https://quantumpackage.github.io/qp2)
* Install from a singularity container<br>
  Singularity containers for x86_64 (amd64) and ARM (aarch64) architectures are available here:<br>
  https://cloud.sylabs.io/library/scemama/trex/qp2-qmcchem <br>
  The repository containing the recipes to build the singularity container is here: https://github.com/TREX-CoE/trex-containers
* [Download the latest release](http://github.com/QuantumPackage/qp2/releases)
* [Read the documentation](https://quantum-package.readthedocs.io) 

# Discussion list

For any questions or announcements regarding QuantumPackage, you can join our discussion list by registering [here](https://groupes.renater.fr/sympa/subscribe/quantum_package) or by sending an email to `quantum_package-request@groupes.renater.fr` .
You can also look over its [archives](https://groupes.renater.fr/sympa/arc/quantum_package).


# Build status

* Master [![master build status](https://github.com/QuantumPackage/qp2/actions/workflows/compilation.yml/badge.svg)](https://github.com/QuantumPackage/qp2/actions/workflows/compilation.yml)
* Development [![dev build status](https://github.com/QuantumPackage/qp2/actions/workflows/compilation.yml/badge.svg?branch=dev-stable)](https://github.com/QuantumPackage/qp2/actions/workflows/compilation.yml)
* Documentation [![Documentation Status](https://readthedocs.org/projects/quantum-package/badge/?version=master)](https://quantum-package.readthedocs.io/en/master)



# Credits

* [TREX Center of Excellence](https://trex-coe.eu)
* [ERC PTEROSOR](https://lcpq.github.io/PTEROSOR)
* [CNRS](http://www.cnrs.fr)
* [Laboratoire de Chimie et Physique Quantiques](http://lcpq.ups-tlse.fr)
* [Laboratoire de Chimie Théorique](http://www.lct.jussieu.fr)
* [Argonne  Leadership Computing  Facility](http://alcf.anl.gov)
* [CALMIP](https://www.calmip.univ-toulouse.fr)


------------------------------

<img src="https://lcpq.github.io/PTEROSOR/img/ERC.png" width="200" />

[TREX: Targeting Real Chemical Accuracy at the Exascale](https://trex-coe.eu) project has received funding from the European Union’s Horizon 2020 - Research and Innovation program - under grant agreement no. 952165. The content of this document does not represent the opinion of the European Union, and the European Union is not responsible for any use that might be made of such content.

[PTEROSOR](https://lcpq.github.io/PTEROSOR) project has received funding from the European Research Council (ERC) under the European Union’s Horizon 2020 research and innovation programme (Grant agreement No. 863481).
