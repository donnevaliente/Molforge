"""Citations for what a project used, as BibTeX (user decisions 2026-11-29).

Three ways to get the file: ``molforge cite DIRECTORY``, **File › Export Citations…**, and the ``citations.bib``
MolForge writes into every job folder and job bundle.

Where the entries come from (nothing is written from memory):

* ``REFS``: the papers each program or method asks to be cited. The journal records were read from their DOI at
  doi.org (Crossref) on 2026-11-29 and only reformatted (author, title, journal, year, volume, number, pages or the
  article number, doi); the MACE entries are the ones the MACE README asks for, as written there; antechamber's README
  asks for the GAFF paper.
* The programs' own lists, copied as written: LAMMPS puts the BibTeX of the code a run used into ``log.lammps``
  (between the ``CITE-CITE-…`` lines; MolForge's production runs no longer pass ``-nocite``), and ORCA writes
  ``<job>.bibtex`` beside each output. An entry with the DOI of one in ``REFS`` is merged into it.
* ``RULES``: which records name which entries. The records are the ones the project already keeps: each structure's
  force field, charge method, packing, cure and import (``structures/*.cjson``, ``system/**/*.cjson``), the protocol
  and job inputs, the saved analysis pipelines and the property results.

A record that cites something in free text only (a reaction's literature, a force-field combination, a potential
the user added) is listed at the top of the file as a comment, so it is not lost and nothing is made up for it.
MolForge itself is not cited until it has a paper or a DOI (user decision 2026-11-29).
"""
from __future__ import annotations

import json
import os
import re
from dataclasses import dataclass, field
from pathlib import Path

# ---------------------------------------------------------------------------------------------------------- entries
REFS: dict[str, str] = {
    # checked against their DOI records at doi.org (Crossref), 2026-11-29
    'lammps': r'''@article{Thompson2022,
  author = {Thompson, Aidan P. and Aktulga, H. Metin and Berger, Richard and Bolintineanu, Dan S. and Brown, W. Michael and Crozier, Paul S. and in ’t Veld, Pieter J. and Kohlmeyer, Axel and Moore, Stan G. and Nguyen, Trung Dac and Shan, Ray and Stevens, Mark J. and Tranchida, Julien and Trott, Christian and Plimpton, Steven J.},
  title = {{LAMMPS - a flexible simulation tool for particle-based materials modeling at the atomic, meso, and continuum scales}},
  journal = {Computer Physics Communications},
  year = {2022},
  volume = {271},
  pages = {108171},
  doi = {10.1016/j.cpc.2021.108171}
}''',
    'gaff': r'''@article{Wang2004,
  author = {Wang, Junmei and Wolf, Romain M. and Caldwell, James W. and Kollman, Peter A. and Case, David A.},
  title = {{Development and testing of a general amber force field}},
  journal = {Journal of Computational Chemistry},
  year = {2004},
  volume = {25},
  number = {9},
  pages = {1157--1174},
  doi = {10.1002/jcc.20035}
}''',
    'antechamber': r'''@article{Wang2006,
  author = {Wang, Junmei and Wang, Wei and Kollman, Peter A. and Case, David A.},
  title = {{Automatic atom type and bond type perception in molecular mechanical calculations}},
  journal = {Journal of Molecular Graphics and Modelling},
  year = {2006},
  volume = {25},
  number = {2},
  pages = {247--260},
  doi = {10.1016/j.jmgm.2005.12.005}
}''',
    'ambertools': r'''@article{Case2023,
  author = {Case, David A. and Aktulga, Hasan Metin and Belfon, Kellon and Cerutti, David S. and Cisneros, G. Andrés and Cruzeiro, Vinícius Wilian D. and Forouzesh, Negin and Giese, Timothy J. and Götz, Andreas W. and Gohlke, Holger and Izadi, Saeed and Kasavajhala, Koushik and Kaymak, Mehmet C. and King, Edward and Kurtzman, Tom and Lee, Tai-Sung and Li, Pengfei and Liu, Jian and Luchko, Tyler and Luo, Ray and Manathunga, Madushanka and Machado, Matias R. and Nguyen, Hai Minh and O’Hearn, Kurt A. and Onufriev, Alexey V. and Pan, Feng and Pantano, Sergio and Qi, Ruxi and Rahnamoun, Ali and Risheh, Ali and Schott-Verdugo, Stephan and Shajan, Akhil and Swails, Jason and Wang, Junmei and Wei, Haixin and Wu, Xiongwu and Wu, Yongxian and Zhang, Shi and Zhao, Shiji and Zhu, Qiang and Cheatham, Thomas E. and Roe, Daniel R. and Roitberg, Adrian and Simmerling, Carlos and York, Darrin M. and Nagan, Maria C. and Merz, Kenneth M.},
  title = {{AmberTools}},
  journal = {Journal of Chemical Information and Modeling},
  year = {2023},
  volume = {63},
  number = {20},
  pages = {6183--6191},
  doi = {10.1021/acs.jcim.3c01153}
}''',
    'resp': r'''@article{Bayly1993,
  author = {Bayly, Christopher I. and Cieplak, Piotr and Cornell, Wendy and Kollman, Peter A.},
  title = {{A well-behaved electrostatic potential based method using charge restraints for deriving atomic charges: the RESP model}},
  journal = {The Journal of Physical Chemistry},
  year = {1993},
  volume = {97},
  number = {40},
  pages = {10269--10280},
  doi = {10.1021/j100142a004}
}''',
    'chelpg': r'''@article{Breneman1990,
  author = {Breneman, Curt M. and Wiberg, Kenneth B.},
  title = {{Determining atom-centered monopoles from molecular electrostatic potentials. The need for high sampling density in formamide conformational analysis}},
  journal = {Journal of Computational Chemistry},
  year = {1990},
  volume = {11},
  number = {3},
  pages = {361--373},
  doi = {10.1002/jcc.540110311}
}''',
    'gasteiger': r'''@article{Gasteiger1980,
  author = {Gasteiger, Johann and Marsili, Mario},
  title = {{Iterative partial equalization of orbital electronegativity—a rapid access to atomic charges}},
  journal = {Tetrahedron},
  year = {1980},
  volume = {36},
  number = {22},
  pages = {3219--3228},
  doi = {10.1016/0040-4020(80)80168-2}
}''',
    'packmol': r'''@article{Martinez2009,
  author = {Martínez, L. and Andrade, R. and Birgin, E. G. and Martínez, J. M.},
  title = {{PACKMOL: A package for building initial configurations for molecular dynamics simulations}},
  journal = {Journal of Computational Chemistry},
  year = {2009},
  volume = {30},
  number = {13},
  pages = {2157--2164},
  doi = {10.1002/jcc.21224}
}''',
    'etkdg': r'''@article{Riniker2015,
  author = {Riniker, Sereina and Landrum, Gregory A.},
  title = {{Better Informed Distance Geometry: Using What We Know To Improve Conformation Generation}},
  journal = {Journal of Chemical Information and Modeling},
  year = {2015},
  volume = {55},
  number = {12},
  pages = {2562--2574},
  doi = {10.1021/acs.jcim.5b00654}
}''',
    'etkdg3': r'''@article{Wang2020,
  author = {Wang, Shuzhe and Witek, Jagna and Landrum, Gregory A. and Riniker, Sereina},
  title = {{Improving Conformer Generation for Small Rings and Macrocycles Based on Distance Geometry and Experimental Torsional-Angle Preferences}},
  journal = {Journal of Chemical Information and Modeling},
  year = {2020},
  volume = {60},
  number = {4},
  pages = {2044--2058},
  doi = {10.1021/acs.jcim.0c00025}
}''',
    'mmff94': r'''@article{Halgren1996,
  author = {Halgren, Thomas A.},
  title = {{Merck molecular force field. I. Basis, form, scope, parameterization, and performance of MMFF94}},
  journal = {Journal of Computational Chemistry},
  year = {1996},
  volume = {17},
  number = {5--6},
  pages = {490--519},
  doi = {10.1002/(SICI)1096-987X(199604)17:5/6<490::AID-JCC1>3.0.CO;2-P}
}''',
    'dreiding': r'''@article{Mayo1990,
  author = {Mayo, S. L. and Olafson, B. D. and Goddard, W. A.},
  title = {{DREIDING: a generic force field for molecular simulations}},
  journal = {The Journal of Physical Chemistry},
  year = {1990},
  volume = {94},
  number = {26},
  pages = {8897--8909},
  doi = {10.1021/j100389a010}
}''',
    'uff': r'''@article{Rappe1992,
  author = {Rappe, A. K. and Casewit, C. J. and Colwell, K. S. and Goddard, W. A. and Skiff, W. M.},
  title = {{UFF, a full periodic table force field for molecular mechanics and molecular dynamics simulations}},
  journal = {Journal of the American Chemical Society},
  year = {1992},
  volume = {114},
  number = {25},
  pages = {10024--10035},
  doi = {10.1021/ja00051a040}
}''',
    'openbabel': r'''@article{OBoyle2011,
  author = {O’Boyle, Noel M and Banck, Michael and James, Craig A and Morley, Chris and Vandermeersch, Tim and Hutchison, Geoffrey R},
  title = {{Open Babel: An open chemical toolbox}},
  journal = {Journal of Cheminformatics},
  year = {2011},
  volume = {3},
  number = {1},
  pages = {33},
  doi = {10.1186/1758-2946-3-33}
}''',
    'xtb': r'''@article{Bannwarth2020,
  author = {Bannwarth, Christoph and Caldeweyher, Eike and Ehlert, Sebastian and Hansen, Andreas and Pracht, Philipp and Seibert, Jakob and Spicher, Sebastian and Grimme, Stefan},
  title = {{Extended tight-binding quantum chemistry methods}},
  journal = {WIREs Computational Molecular Science},
  year = {2020},
  volume = {11},
  number = {2},
  pages = {e1493},
  doi = {10.1002/wcms.1493}
}''',
    'gfn2': r'''@article{Bannwarth2019,
  author = {Bannwarth, Christoph and Ehlert, Sebastian and Grimme, Stefan},
  title = {{GFN2-xTB—An Accurate and Broadly Parametrized Self-Consistent Tight-Binding Quantum Chemical Method with Multipole Electrostatics and Density-Dependent Dispersion Contributions}},
  journal = {Journal of Chemical Theory and Computation},
  year = {2019},
  volume = {15},
  number = {3},
  pages = {1652--1671},
  doi = {10.1021/acs.jctc.8b01176}
}''',
    'orca5': r'''@article{Neese2022,
  author = {Neese, Frank},
  title = {{Software update: The ORCA program system—Version 5.0}},
  journal = {WIREs Computational Molecular Science},
  year = {2022},
  volume = {12},
  number = {5},
  pages = {e1606},
  doi = {10.1002/wcms.1606}
}''',
    'orca6': r'''@article{Neese2025,
  author = {Neese, Frank},
  title = {{Software Update: The ORCA Program System—Version 6.0}},
  journal = {WIREs Computational Molecular Science},
  year = {2025},
  volume = {15},
  number = {2},
  pages = {e70019},
  doi = {10.1002/wcms.70019}
}''',
    'tip3p': r'''@article{Jorgensen1983,
  author = {Jorgensen, William L. and Chandrasekhar, Jayaraman and Madura, Jeffry D. and Impey, Roger W. and Klein, Michael L.},
  title = {{Comparison of simple potential functions for simulating liquid water}},
  journal = {The Journal of Chemical Physics},
  year = {1983},
  volume = {79},
  number = {2},
  pages = {926--935},
  doi = {10.1063/1.445869}
}''',
    'oplsaa': r'''@article{Jorgensen1996,
  author = {Jorgensen, William L. and Maxwell, David S. and Tirado-Rives, Julian},
  title = {{Development and Testing of the OPLS All-Atom Force Field on Conformational Energetics and Properties of Organic Liquids}},
  journal = {Journal of the American Chemical Society},
  year = {1996},
  volume = {118},
  number = {45},
  pages = {11225--11236},
  doi = {10.1021/ja9621760}
}''',
    'foyer': r'''@article{Klein2019,
  author = {Klein, Christoph and Summers, Andrew Z. and Thompson, Matthew W. and Gilmer, Justin B. and McCabe, Clare and Cummings, Peter T. and Sallai, Janos and Iacovella, Christopher R.},
  title = {{Formalizing atom-typing and the dissemination of force fields with foyer}},
  journal = {Computational Materials Science},
  year = {2019},
  volume = {167},
  pages = {215--227},
  doi = {10.1016/j.commatsci.2019.05.026}
}''',
    'pcff': r'''@article{Sun1994,
  author = {Sun, Huai and Mumby, Stephen J. and Maple, Jon R. and Hagler, Arnold T.},
  title = {{An ab Initio CFF93 All-Atom Force Field for Polycarbonates}},
  journal = {Journal of the American Chemical Society},
  year = {1994},
  volume = {116},
  number = {7},
  pages = {2978--2987},
  doi = {10.1021/ja00086a030}
}''',
    'pcff2': r'''@article{Hwang1994,
  author = {Hwang, M. J. and Stockfisch, T. P. and Hagler, A. T.},
  title = {{Derivation of Class II Force Fields. 2. Derivation and Characterization of a Class II Force Field, CFF93, for the Alkyl Functional Group and Alkane Molecules}},
  journal = {Journal of the American Chemical Society},
  year = {1994},
  volume = {116},
  number = {6},
  pages = {2515--2525},
  doi = {10.1021/ja00085a036}
}''',
    'compass': r'''@article{Sun1998,
  author = {Sun, H.},
  title = {{COMPASS: An ab Initio Force-Field Optimized for Condensed-Phase Applications—Overview with Details on Alkane and Benzene Compounds}},
  journal = {The Journal of Physical Chemistry B},
  year = {1998},
  volume = {102},
  number = {38},
  pages = {7338--7364},
  doi = {10.1021/jp980939v}
}''',
    'iff': r'''@article{Heinz2013,
  author = {Heinz, Hendrik and Lin, Tzu-Jen and Kishore Mishra, Ratan and Emami, Fateme S.},
  title = {{Thermodynamically Consistent Force Fields for the Assembly of Inorganic, Organic, and Biological Nanostructures: The INTERFACE Force Field}},
  journal = {Langmuir},
  year = {2013},
  volume = {29},
  number = {6},
  pages = {1754--1765},
  doi = {10.1021/la3038846}
}''',
    'bondreact': r'''@article{Gissinger2017,
  author = {Gissinger, Jacob R. and Jensen, Benjamin D. and Wise, Kristopher E.},
  title = {{Modeling chemical reactions in classical molecular dynamics simulations}},
  journal = {Polymer},
  year = {2017},
  volume = {128},
  pages = {211--217},
  doi = {10.1016/j.polymer.2017.09.038}
}''',
    'reacter': r'''@article{Gissinger2020,
  author = {Gissinger, Jacob R. and Jensen, Benjamin D. and Wise, Kristopher E.},
  title = {{REACTER: A Heuristic Method for Reactive Molecular Dynamics}},
  journal = {Macromolecules},
  year = {2020},
  volume = {53},
  number = {22},
  pages = {9953--9961},
  doi = {10.1021/acs.macromol.0c02012}
}''',
    'maceoff': r'''@article{Kovacs2025,
  author = {Kovács, Dávid Péter and Moore, J. Harry and Browning, Nicholas J. and Batatia, Ilyes and Horton, Joshua T. and Pu, Yixuan and Kapil, Venkat and Witt, William C. and Magdău, Ioan-Bogdan and Cole, Daniel J. and Csányi, Gábor},
  title = {{MACE-OFF: Short-Range Transferable Machine Learning Force Fields for Organic Molecules}},
  journal = {Journal of the American Chemical Society},
  year = {2025},
  volume = {147},
  number = {21},
  pages = {17598--17611},
  doi = {10.1021/jacs.4c07099}
}''',
    'ase': r'''@article{HjorthLarsen2017,
  author = {Hjorth Larsen, Ask and Jørgen Mortensen, Jens and Blomqvist, Jakob and Castelli, Ivano E and Christensen, Rune and Dułak, Marcin and Friis, Jesper and Groves, Michael N and Hammer, Bjørk and Hargus, Cory and Hermes, Eric D and Jennings, Paul C and Bjerre Jensen, Peter and Kermode, James and Kitchin, John R and Leonhard Kolsbjerg, Esben and Kubal, Joseph and Kaasbjerg, Kristen and Lysgaard, Steen and Bergmann Maronsson, Jón and Maxson, Tristan and Olsen, Thomas and Pastewka, Lars and Peterson, Andrew and Rostgaard, Carsten and Schiøtz, Jakob and Schütt, Ole and Strange, Mikkel and Thygesen, Kristian S and Vegge, Tejs and Vilhelmsen, Lasse and Walter, Michael and Zeng, Zhenhua and Jacobsen, Karsten W},
  title = {{The atomic simulation environment—a Python library for working with atoms}},
  journal = {Journal of Physics: Condensed Matter},
  year = {2017},
  volume = {29},
  number = {27},
  pages = {273002},
  doi = {10.1088/1361-648X/aa680e}
}''',
    'cordero2008': r'''@article{Cordero2008,
  author = {Cordero, Beatriz and G{\'o}mez, Ver{\'o}nica and Platero-Prats, Ana E. and Rev{\'e}s, Marc and Echeverr{\'i}a, Jorge and Cremades, Eduard and Barrag{\'a}n, Flavia and Alvarez, Santiago},
  title = {{Covalent radii revisited}},
  journal = {Dalton Transactions},
  year = {2008},
  number = {21},
  pages = {2832--2838},
  doi = {10.1039/b801115j}
}''',
    'freud': r'''@article{Ramasubramani2020,
  author = {Ramasubramani, Vyas and Dice, Bradley D. and Harper, Eric S. and Spellings, Matthew P. and Anderson, Joshua A. and Glotzer, Sharon C.},
  title = {{freud: A software suite for high throughput analysis of particle simulation data}},
  journal = {Computer Physics Communications},
  year = {2020},
  volume = {254},
  pages = {107275},
  doi = {10.1016/j.cpc.2020.107275}
}''',
    'pymatgen': r'''@article{Ong2013,
  author = {Ong, Shyue Ping and Richards, William Davidson and Jain, Anubhav and Hautier, Geoffroy and Kocher, Michael and Cholia, Shreyas and Gunter, Dan and Chevrier, Vincent L. and Persson, Kristin A. and Ceder, Gerbrand},
  title = {{Python Materials Genomics (pymatgen): A robust, open-source python library for materials analysis}},
  journal = {Computational Materials Science},
  year = {2013},
  volume = {68},
  pages = {314--319},
  doi = {10.1016/j.commatsci.2012.10.028}
}''',
    'scipy': r'''@article{Virtanen2020,
  author = {Virtanen, Pauli and Gommers, Ralf and Oliphant, Travis E. and Haberland, Matt and Reddy, Tyler and Cournapeau, David and Burovski, Evgeni and Peterson, Pearu and Weckesser, Warren and Bright, Jonathan and van der Walt, Stéfan J. and Brett, Matthew and Wilson, Joshua and Millman, K. Jarrod and Mayorov, Nikolay and Nelson, Andrew R. J. and Jones, Eric and Kern, Robert and Larson, Eric and Carey, C J and Polat, İlhan and Feng, Yu and Moore, Eric W. and VanderPlas, Jake and Laxalde, Denis and Perktold, Josef and Cimrman, Robert and Henriksen, Ian and Quintero, E. A. and Harris, Charles R. and Archibald, Anne M. and Ribeiro, Antônio H. and Pedregosa, Fabian and van Mulbregt, Paul and Vijaykumar, Aditya and Bardelli, Alessandro Pietro and Rothberg, Alex and Hilboll, Andreas and Kloeckner, Andreas and Scopatz, Anthony and Lee, Antony and Rokem, Ariel and Woods, C. Nathan and Fulton, Chad and Masson, Charles and Häggström, Christian and Fitzgerald, Clark and Nicholson, David A. and Hagen, David R. and Pasechnik, Dmitrii V. and Olivetti, Emanuele and Martin, Eric and Wieser, Eric and Silva, Fabrice and Lenders, Felix and Wilhelm, Florian and Young, G. and Price, Gavin A. and Ingold, Gert-Ludwig and Allen, Gregory E. and Lee, Gregory R. and Audren, Hervé and Probst, Irvin and Dietrich, Jörg P. and Silterra, Jacob and Webber, James T and Slavič, Janko and Nothman, Joel and Buchner, Johannes and Kulick, Johannes and Schönberger, Johannes L. and de Miranda Cardoso, José Vinícius and Reimer, Joscha and Harrington, Joseph and Rodríguez, Juan Luis Cano and Nunez-Iglesias, Juan and Kuczynski, Justin and Tritz, Kevin and Thoma, Martin and Newville, Matthew and Kümmerer, Matthias and Bolingbroke, Maximilian and Tartre, Michael and Pak, Mikhail and Smith, Nathaniel J. and Nowaczyk, Nikolai and Shebanov, Nikolay and Pavlyk, Oleksandr and Brodtkorb, Per A. and Lee, Perry and McGibbon, Robert T. and Feldbauer, Roman and Lewis, Sam and Tygier, Sam and Sievert, Scott and Vigna, Sebastiano and Peterson, Stefan and More, Surhud and Pudlik, Tadeusz and Oshima, Takuya and Pingel, Thomas J. and Robitaille, Thomas P. and Spura, Thomas and Jones, Thouis R. and Cera, Tim and Leslie, Tim and Zito, Tiziano and Krauss, Tom and Upadhyay, Utkarsh and Halchenko, Yaroslav O. and Vázquez-Baeza, Yoshiki},
  title = {{SciPy 1.0: fundamental algorithms for scientific computing in Python}},
  journal = {Nature Methods},
  year = {2020},
  volume = {17},
  number = {3},
  pages = {261--272},
  doi = {10.1038/s41592-019-0686-2}
}''',
    'numpy': r'''@article{Harris2020,
  author = {Harris, Charles R. and Millman, K. Jarrod and van der Walt, Stéfan J. and Gommers, Ralf and Virtanen, Pauli and Cournapeau, David and Wieser, Eric and Taylor, Julian and Berg, Sebastian and Smith, Nathaniel J. and Kern, Robert and Picus, Matti and Hoyer, Stephan and van Kerkwijk, Marten H. and Brett, Matthew and Haldane, Allan and del Río, Jaime Fernández and Wiebe, Mark and Peterson, Pearu and Gérard-Marchant, Pierre and Sheppard, Kevin and Reddy, Tyler and Weckesser, Warren and Abbasi, Hameer and Gohlke, Christoph and Oliphant, Travis E.},
  title = {{Array programming with NumPy}},
  journal = {Nature},
  year = {2020},
  volume = {585},
  number = {7825},
  pages = {357--362},
  doi = {10.1038/s41586-020-2649-2}
}''',
    'typelabel': r'''@article{Gissinger2024,
  author = {Gissinger, Jacob R. and Nikiforov, Ilia and Afshar, Yaser and Waters, Brendon and Choi, Moon-ki and Karls, Daniel S. and Stukowski, Alexander and Im, Wonpil and Heinz, Hendrik and Kohlmeyer, Axel and Tadmor, Ellad B.},
  title = {{Type Label Framework for Bonded Force Fields in LAMMPS}},
  journal = {The Journal of Physical Chemistry B},
  year = {2024},
  volume = {128},
  number = {13},
  pages = {3282--3297},
  doi = {10.1021/acs.jpcb.3c08419}
}''',
    'hf3c': r'''@article{Sure2013,
  author = {Sure, Rebecca and Grimme, Stefan},
  title = {{Corrected small basis set Hartree-Fock method for large systems}},
  journal = {Journal of Computational Chemistry},
  year = {2013},
  volume = {34},
  number = {19},
  pages = {1672--1685},
  doi = {10.1002/jcc.23317}
}''',
    'r2scan3c': r'''@article{Grimme2021,
  author = {Grimme, Stefan and Hansen, Andreas and Ehlert, Sebastian and Mewes, Jan-Michael},
  title = {{r2SCAN-3c: A “Swiss army knife” composite electronic-structure method}},
  journal = {The Journal of Chemical Physics},
  year = {2021},
  volume = {154},
  number = {6},
  pages = {064103},
  doi = {10.1063/5.0040021}
}''',
    # the MACE README's own entries (mace-torch 0.3.17 METADATA, "References"), as written there
    'mace': r'''@inproceedings{Batatia2022mace,
  title={{MACE}: Higher Order Equivariant Message Passing Neural Networks for Fast and Accurate Force Fields},
  author={Ilyes Batatia and David Peter Kovacs and Gregor N. C. Simm and Christoph Ortner and Gabor Csanyi},
  booktitle={Advances in Neural Information Processing Systems},
  editor={Alice H. Oh and Alekh Agarwal and Danielle Belgrave and Kyunghyun Cho},
  year={2022},
  url={https://openreview.net/forum?id=YPpSngE-ZU}
}''',
    'mace_design': r'''@misc{Batatia2022Design,
  title = {The Design Space of E(3)-Equivariant Atom-Centered Interatomic Potentials},
  author = {Batatia, Ilyes and Batzner, Simon and Kov{\'a}cs, D{\'a}vid P{\'e}ter and Musaelian, Albert and Simm, Gregor N. C. and Drautz, Ralf and Ortner, Christoph and Kozinsky, Boris and Cs{\'a}nyi, G{\'a}bor},
  year = {2022},
  number = {arXiv:2205.06643},
  eprint = {2205.06643},
  eprinttype = {arxiv},
  doi = {10.48550/arXiv.2205.06643},
  archiveprefix = {arXiv}
}''',
    # the MACE README asks MACE-MP users to cite arXiv:2401.00096; the record is arXiv's (DataCite, via doi.org)
    'macemp': r'''@misc{Batatia2024,
  author = {Batatia, Ilyes and Benner, Philipp and Chiang, Yuan and Elena, Alin M. and Kov{\'a}cs, D{\'a}vid P. and others},
  title = {{A foundation model for atomistic materials chemistry}},
  year = {2024},
  eprint = {2401.00096},
  eprinttype = {arxiv},
  doi = {10.48550/arXiv.2401.00096}
}''',
    # the UMA model card (huggingface.co/facebook/UMA, README "Citation", read 2026-12-20) asks for this entry, as
    # written there; the FAIR Chemistry License v1 (1.b.ii) asks publications to acknowledge the model
    'uma': r'''@misc{wood2025umafamilyuniversalmodels,
      title={UMA: A Family of Universal Models for Atoms}, 
      author={Brandon M. Wood and Misko Dzamba and Xiang Fu and Meng Gao and Muhammed Shuaibi and Luis Barroso-Luque and Kareem Abdelmaqsoud and Vahe Gharakhanyan and John R. Kitchin and Daniel S. Levine and Kyle Michel and Anuroop Sriram and Taco Cohen and Abhishek Das and Ammar Rizvi and Sushree Jagriti Sahoo and Zachary W. Ulissi and C. Lawrence Zitnick},
      year={2025},
      eprint={2506.23971},
      archivePrefix={arXiv},
      primaryClass={cs.LG},
      url={https://arxiv.org/abs/2506.23971}, 
}''',
    # RDKit asks for its name, its site and the Zenodo concept DOI (which always resolves to the newest release)
    'rdkit': r'''@misc{RDKit,
  title = {{RDKit: Open-source cheminformatics}},
  howpublished = {\url{https://www.rdkit.org}},
  doi = {10.5281/zenodo.591637}
}''',
}

# what each entry is, for the summary MolForge shows
WHAT = {
    "lammps": "LAMMPS", "gaff": "GAFF", "antechamber": "antechamber (AmberTools)", "ambertools": "AmberTools",
    "resp": "RESP charges", "chelpg": "CHELPG charges", "gasteiger": "Gasteiger charges", "packmol": "Packmol",
    "rdkit": "RDKit", "etkdg": "ETKDG", "etkdg3": "ETKDG v3", "mmff94": "MMFF94", "uff": "UFF", "dreiding": "DREIDING",
    "openbabel": "Open Babel", "xtb": "xtb", "gfn2": "GFN2-xTB", "orca5": "ORCA", "orca6": "ORCA 6",
    "tip3p": "TIP3P water", "oplsaa": "OPLS-AA", "foyer": "foyer (OPLS-AA typing)", "pcff": "PCFF", "pcff2": "PCFF",
    "compass": "COMPASS", "iff": "INTERFACE FF", "bondreact": "fix bond/react", "reacter": "REACTER (fix bond/react)",
    "mace": "MACE", "mace_design": "MACE", "macemp": "MACE-MP", "maceoff": "MACE-OFF", "ase": "ASE", "uma": "UMA",
    "cordero2008": "Cordero covalent radii", "freud": "freud", "pymatgen": "pymatgen", "scipy": "SciPy", "numpy": "NumPy", "typelabel": "LAMMPS type labels", "hf3c": "HF-3c",
    "r2scan3c": "r2SCAN-3c",
}

CITE_LINE = re.compile(r"^CITE-CITE-CITE")
DOI_FIELD = re.compile(r"\bdoi\s*=\s*[{\"]\s*(?:https?://(?:dx\.)?doi\.org/)?([^}\"\s]+)", re.I)
KEY_OF = re.compile(r"^@(\w+)\s*\{\s*([^,\s]+)\s*,")


def _doi(entry: str) -> str:
    m = DOI_FIELD.search(entry)
    return m.group(1).lower().rstrip(".,") if m else ""


_REF_BY_DOI = {d: k for k, e in REFS.items() if (d := _doi(e))}


def _key(entry: str) -> str:
    m = KEY_OF.match(entry.strip())
    return m.group(2) if m else ""


# ---------------------------------------------------------------------------------------------------------- collection
@dataclass
class Citations:
    """Entries in the order first named, each with what it was used for."""
    why: dict[str, list[str]] = field(default_factory=dict)            # REFS id -> reasons
    external: dict[str, tuple[str, list[str]]] = field(default_factory=dict)   # its key -> (entry, reasons)
    notes: dict[str, list[str]] = field(default_factory=dict)          # a free-text citation -> where it is recorded
    order: list[tuple[str, str]] = field(default_factory=list)         # ("ref"|"ext", id)

    def add(self, ref: str, reason: str) -> None:
        if ref not in REFS:
            raise KeyError(f"no citation {ref!r}")
        if ref not in self.why:
            self.why[ref] = []
            self.order.append(("ref", ref))
        if reason not in self.why[ref]:
            self.why[ref].append(reason)

    def add_entry(self, entry: str, reason: str) -> None:
        """An entry a program wrote itself (LAMMPS, ORCA): merged into ``REFS`` by DOI, else kept as written."""
        entry = entry.strip()
        doi, key = _doi(entry), _key(entry)
        if not key:
            return
        norm = _norm(entry)
        if doi in _REF_BY_DOI or norm in _REF_BY_TITLE:
            self.add(_REF_BY_DOI.get(doi) or _REF_BY_TITLE[norm], reason)
            return
        for k, (e, reasons) in self.external.items():
            if (doi and _doi(e) == doi) or _norm(e) == norm:
                if reason not in reasons:
                    reasons.append(reason)
                return
        k = key
        while k in self.external or any(_key(REFS[r]) == k for r in REFS):
            k += "b"
        if k != key:
            entry = entry.replace(key, k, 1)
        self.external[k] = (entry, [reason])
        self.order.append(("ext", k))

    def note(self, text: str, where: str) -> None:
        text = " ".join(str(text).split())
        if text and where not in self.notes.setdefault(text, []):
            self.notes[text].append(where)

    def merge(self, other: Citations) -> None:
        for kind, k in other.order:
            if kind == "ref":
                for r in other.why[k]:
                    self.add(k, r)
            else:
                e, reasons = other.external[k]
                for r in reasons:
                    self.add_entry(e, r)
        for t, wh in other.notes.items():
            for w in wh:
                self.note(t, w)

    def __len__(self) -> int:
        return len(self.order)

    def keys(self) -> list[str]:
        return [_key(REFS[k]) if kind == "ref" else k for kind, k in self.order]

    def summary(self) -> list[str]:
        """One line per entry: its BibTeX key, what it is, and the first reason."""
        out = []
        for kind, k in self.order:
            if kind == "ref":
                reasons = self.why[k]
                out.append(f"{_key(REFS[k])}: {WHAT.get(k, k)} ({reasons[0]}"
                           + (f"; and {len(reasons) - 1} more" if len(reasons) > 1 else "") + ")")
            else:
                e, reasons = self.external[k]
                out.append(f"{k}: {_title(e) or 'entry'} ({reasons[0]}"
                           + (f"; and {len(reasons) - 1} more" if len(reasons) > 1 else "") + ")")
        return out

    def bibtex(self, title: str) -> str:
        lines = [f"% Citations for {title}, written by MolForge.",
                 "% Each entry is a paper that a program or method MolForge used for this work asks to be cited;",
                 "% the comment above it says what it was used for. Entries from log.lammps and ORCA's .bibtex files",
                 "% are the programs' own lists, copied as written.", "%"]
        if self.notes:
            lines.append("% Also recorded, as free text only (no BibTeX entry was made for these):")
            for t, wh in self.notes.items():
                lines.append(f"%   {t}  [{', '.join(wh)}]")
            lines.append("%")
        lines.append("")
        for kind, k in self.order:
            entry, reasons = (REFS[k], self.why[k]) if kind == "ref" else self.external[k]
            for r in reasons[:3]:
                lines.append(f"% used for: {r}")
            if len(reasons) > 3:
                lines.append(f"% … and {len(reasons) - 3} more")
            lines += [entry, ""]
        return "\n".join(lines)


def _title(entry: str) -> str:
    """An entry's title without braces or line breaks ("{GPU}-Accelerated {T}ersoff …" -> "GPU-Accelerated …")."""
    m = re.search(r"\btitle\s*=\s*", entry, re.I)
    if not m:
        return ""
    s = entry[m.end():]
    if s[:1] == '"':
        k = s.find('"', 1)
        raw = s[1:k if k > 0 else None]
    else:
        depth, end = 0, len(s)
        for i, ch in enumerate(s):
            depth += {"{": 1, "}": -1}.get(ch, 0)
            if depth == 0:
                end = i + 1
                break
        raw = s[:end]
    return " ".join(raw.replace("{", "").replace("}", "").split())


def _norm(entry: str) -> str:
    t = _title(entry)
    return re.sub(r"\W+", "", t).lower() if t else entry


_REF_BY_TITLE = {_norm(e): k for k, e in REFS.items() if _title(e)}


# ---------------------------------------------------------------------------------------------------------- the rules
def from_meta(c: Citations, meta: dict, where: str) -> None:
    """The entries one structure's records name (a ``System.meta``: force field, charges, packing, cure, import)."""
    imp = meta.get("import") or {}
    reader = str(imp.get("reader", ""))
    if imp:
        if "Open Babel" in reader:
            c.add("openbabel", f"reading {imp.get('file', 'a structure file')} ({where})")
        elif "RDKit" in reader:
            c.add("rdkit", f"reading {imp.get('file', 'a structure file')} ({where})")
        elif "ASE" in reader:
            c.add("ase", f"reading {imp.get('file', 'a structure file')} ({where})")
    elif meta.get("smiles") or meta.get("polymer"):
        what = "the polymer chain" if meta.get("polymer") else "the molecule"
        c.add("rdkit", f"building {what} ({where})")
        c.add("etkdg3", f"3D coordinates of {what} (ETKDG v3 distance geometry; {where})")
        c.add("etkdg", f"3D coordinates of {what} (ETKDG; {where})")
    opt = meta.get("optimisation") or {}
    if opt:
        if "Open Babel" in str(opt.get("engine", "")):
            c.add("openbabel", f"the starting-geometry optimisation ({where})")
        f = str(opt.get("force_field", "")).upper()
        for name, ref in (("UFF", "uff"), ("MMFF94", "mmff94"), ("GAFF", "gaff")):
            if f.startswith(name):
                c.add(ref, f"the starting-geometry optimisation with {name} ({where})")
    _forcefield(c, meta.get("forcefield") or {}, where)
    if str(meta.get("water_model", "")).upper().startswith("TIP3P"):
        c.add("tip3p", f"the water ({where})")
    combo = (meta.get("forcefields") or {}).get("combination")
    if combo:
        c.note(combo, f"the force-field combination ({where})")
    _charges(c, meta.get("charges") or {}, where)
    if meta.get("packing") or meta.get("mixture"):
        c.add("packmol", f"packing the box ({where})")
    cross = meta.get("crosslink") or {}
    if cross:
        if cross.get("engine") == "bond/react":
            c.add("bondreact", f"the cure with fix bond/react ({where})")
            c.add("reacter", f"the cure with fix bond/react ({where})")
        for t in cross.get("citations") or []:
            c.note(t, f"the reaction of recipe {cross.get('recipe', '?')} ({where})")
    if meta.get("interface") or meta.get("iff_model"):
        c.add("iff", f"the mineral or interface model ({where})")


def _forcefield(c: Citations, ff: dict, where: str) -> None:
    name = str(ff.get("name", "")).upper()
    if not name:
        return
    known = True
    if name.startswith("GAFF"):
        c.add("gaff", f"{ff.get('name')} types and parameters ({where})")
        c.add("antechamber", f"atom typing with antechamber and parmchk2 ({where})")
        c.add("ambertools", f"antechamber, parmchk2 and the force-field file from AmberTools ({where})")
    elif name.startswith("TIP3P"):
        c.add("tip3p", f"the water model ({where})")
    elif name.startswith("OPLS"):
        c.add("oplsaa", f"OPLS-AA parameters ({where})")
        c.add("foyer", f"OPLS-AA atom typing with foyer ({where})")
    elif "INTERFACE" in name or name.startswith("IFF") or name.endswith("IFF"):
        c.add("iff", f"INTERFACE FF parameters ({where})")
        c.add("pcff", f"the PCFF form INTERFACE FF extends ({where})")
        c.add("pcff2", f"the PCFF form INTERFACE FF extends ({where})")
    elif name.startswith("PCFF"):
        c.add("pcff", f"PCFF parameters ({where})")
        c.add("pcff2", f"PCFF parameters ({where})")
    elif name.startswith("COMPASS"):
        c.add("compass", f"COMPASS parameters ({where})")
    elif name.startswith("UFF"):
        c.add("uff", f"UFF types and parameters ({where})")
        c.add("rdkit", f"UFF typing and parameters from RDKit ({where})")
    elif name.startswith("DREIDING"):
        c.add("dreiding", f"DREIDING parameters ({where})")
    elif str(ff.get("kind", "")).lower() == "mace" or "MACE" in name:
        c.add("mace", f"the MACE potential {ff.get('name')} ({where})")
        c.add("mace_design", f"the MACE potential {ff.get('name')} ({where})")
        cit = str(ff.get("citation", ""))
        if "MACE-MP" in cit or "2401.00096" in cit:
            c.add("macemp", f"the foundation model {ff.get('name')} ({where})")
        elif "MACE-OFF" in cit:
            c.add("maceoff", f"the foundation model {ff.get('name')} ({where})")
        elif cit:
            c.note(cit, f"the potential {ff.get('name')} ({where})")
    elif str(ff.get("kind", "")).lower() == "fairchem":
        cit = str(ff.get("citation", ""))
        if name.startswith("UMA") or "2506.23971" in cit:
            c.add("uma", f"the fairchem model {ff.get('name')} ({where})")
        if cit and "2506.23971" not in cit:
            c.note(cit, f"the potential {ff.get('name')} ({where})")
    else:
        known = False
    if not known and ff.get("citation"):
        c.note(ff["citation"], f"the force field {ff.get('name')} ({where})")


def _charges(c: Citations, ch: dict, where: str) -> None:
    model = str(ch.get("model", "")).lower()
    method = str(ch.get("method", "")).lower()
    if model.startswith("resp") or method.startswith("resp"):
        c.add("resp", f"RESP charges ({where})")
        c.add("ambertools", f"the RESP fit with AmberTools resp ({where})")
        c.add("orca5", f"the HF/6-31G* electrostatic potentials for RESP ({where})")
        c.add("xtb", f"the conformer search for RESP (GFN2-xTB with xtb; {where})")
        c.add("gfn2", f"the conformer search for RESP ({where})")
    elif model == "chelpg" or method.startswith("chelpg"):
        c.add("chelpg", f"CHELPG charges ({where})")
        c.add("orca5", f"the HF/6-31G* electrostatic potential for CHELPG ({where})")
    elif model == "gasteiger" or method.startswith("gasteiger"):
        c.add("gasteiger", f"Gasteiger preview charges ({where})")
        c.add("rdkit", f"Gasteiger preview charges, computed by RDKit ({where})")


def from_inputs(c: Citations, folder: Path, where: str) -> None:
    """A LAMMPS job's input files: LAMMPS itself, fix bond/react in the script, type labels in a data file."""
    folder = Path(folder)
    files = [p for p in sorted(folder.iterdir()) if p.is_file()] if folder.is_dir() else []
    scripts = [p for p in files if p.name.startswith("in.") or p.suffix == ".lmp"]
    if not scripts:
        return
    c.add("lammps", f"the simulations ({where})")
    for p in scripts:
        if re.search(r"^\s*fix\s+\S+\s+\S+\s+bond/react\b", _text(p), re.M):
            c.add("bondreact", f"fix bond/react in {p.name} ({where})")
            c.add("reacter", f"fix bond/react in {p.name} ({where})")
    for p in files:
        if p.name.startswith("data.") and "Type Labels" in _text(p, 200_000):
            c.add("typelabel", f"the type labels in {p.name}, which LAMMPS asks to cite ({where})")
            break


def from_lammps_log(c: Citations, text: str, where: str) -> None:
    """The BibTeX LAMMPS wrote between its ``CITE-CITE-…`` lines (29Aug2024 and later: in the log itself). Each
    ``- feature: doi…`` line names the DOIs of the entries that follow it; an entry without a doi field gets its own
    from that line, in order, so it merges with the checked entry of the same paper."""
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        if CITE_LINE.match(lines[i]):
            j = i + 1
            while j < len(lines) and not CITE_LINE.match(lines[j]):
                j += 1
            items, cur = [], None
            for ln in lines[i + 1:j]:
                if ln.startswith("- "):
                    cur = [re.findall(r"(?:doi:|https?://(?:dx\.)?doi\.org/)(10\.[^\s,]+)", ln), []]
                    items.append(cur)
                elif cur is not None:
                    cur[1].append(ln)
            for dois, body in items:
                entries = _entries("\n".join(body))
                for k, entry in enumerate(entries):
                    if not _doi(entry) and len(dois) == len(entries):
                        entry = entry.rstrip().rstrip("}").rstrip().rstrip(",") + f",\n doi = {{{dois[k]}}}\n}}"
                    c.add_entry(entry, f"listed by LAMMPS in {where}")
            i = j + 1
        else:
            i += 1


def from_bibtex(c: Citations, text: str, why: str) -> None:
    for entry in _entries(text):
        c.add_entry(entry, why)


def _entries(text: str) -> list[str]:
    """The ``@type{key, …}`` entries of a BibTeX text, by brace depth."""
    out, i = [], 0
    while (s := text.find("@", i)) >= 0:
        b = text.find("{", s)
        if b < 0 or not re.match(r"@\w+\s*$", text[s:b]):
            i = s + 1
            continue
        depth, j = 0, b
        while j < len(text):
            depth += {"{": 1, "}": -1}.get(text[j], 0)
            if depth == 0:
                break
            j += 1
        out.append(text[s:j + 1])
        i = j + 1
    return out


def _text(p: Path, limit: int | None = None) -> str:
    try:
        with open(p, encoding="utf-8", errors="replace") as f:
            return f.read(limit) if limit else f.read()
    except OSError:
        return ""


def _meta_of(p: Path) -> dict:
    try:
        return json.loads(p.read_text(encoding="utf-8")).get("molforge", {}).get("meta", {}) or {}
    except (OSError, ValueError):
        return {}


# ---------------------------------------------------------------------------------------------------------- a project
SKIP = {".git", "__pycache__"}


def structure_records(project, c: Citations) -> None:
    root = Path(project.root)
    for p in sorted(root.glob("structures/*.cjson")) + sorted(root.glob("system/**/*.cjson")):
        from_meta(c, _meta_of(p), p.relative_to(root).as_posix())


def for_project(project) -> Citations:
    """Everything the project's records say it used, plus what LAMMPS and ORCA listed in its job folders."""
    root = Path(project.root)
    c = Citations()
    structure_records(project, c)
    for p in sorted(root.glob("protocol/in.*")) + sorted(root.glob("protocol/property/*/in.*")):
        c.add("lammps", f"the simulations ({p.relative_to(root).as_posix()})")
        if re.search(r"^\s*fix\s+\S+\s+\S+\s+bond/react\b", _text(p), re.M):
            c.add("bondreact", f"fix bond/react in {p.relative_to(root).as_posix()}")
            c.add("reacter", f"fix bond/react in {p.relative_to(root).as_posix()}")
    for p in sorted(root.glob("system/data.*")):
        if "Type Labels" in _text(p, 200_000):
            c.add("typelabel", f"the type labels in {p.relative_to(root).as_posix()}, which LAMMPS asks to cite")
            break
    for d, dirs, names in _walk(root):
        rel = Path(d).relative_to(root).as_posix()
        if "log.lammps" in names:
            from_lammps_log(c, _text(Path(d) / "log.lammps"), f"{rel}/log.lammps")
        for n in names:
            if n.endswith(".bibtex"):
                from_bibtex(c, _text(Path(d) / n), f"listed by ORCA in {rel}/{n}")
    _analysis(project, c)
    return c


def _walk(root: Path):
    for d, dirs, names in os.walk(root):
        dirs[:] = sorted(x for x in dirs if x not in SKIP)
        yield d, dirs, sorted(names)


def _analysis(project, c: Citations) -> None:
    root = Path(project.root)
    try:
        from .analysis.pipeline import script
        from .analysis.pipeline.pipeline import MODIFIERS
    except Exception:          # pragma: no cover - analysis is part of core
        return
    for name in script.names(root):
        rel = f"analysis/analysis_{name}.py"
        text = _text(root / rel)
        for cls_name, cls in MODIFIERS.items():
            if re.search(rf"\b{re.escape(cls_name)}\s*\(", text):
                for ref in getattr(cls, "cites", ()):
                    c.add(ref, f"the {getattr(cls, 'title', cls_name)} modifier ({rel})")
    for g in project.groups():
        if g.get("property") in ("tg_scan", "tg") and g.get("summary"):      # tg.py fits with scipy.optimize
            c.add("scipy", f"the Tg fits (group {g.get('id')})")


def write(path: Path, c: Citations, title: str) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(c.bibtex(title), encoding="utf-8", newline="\n")
    return path


def write_project(project, path: Path | None = None) -> tuple[Path, Citations]:
    c = for_project(project)
    return write(path or Path(project.root) / "citations.bib", c, f"the MolForge project {project.name}"), c


# ---------------------------------------------------------------------------------------------------------- one job
def for_job(project, folder: Path, extra: Citations | None = None) -> Citations:
    """What one job used: the project's structure records, the job's inputs, and what LAMMPS and ORCA listed in
    the folder (after it ran)."""
    folder = Path(folder)
    c = Citations()
    if project is not None:
        structure_records(project, c)
    from_inputs(c, folder, "this job's input files")
    if extra is not None:
        c.merge(extra)
    if (folder / "log.lammps").exists():
        from_lammps_log(c, _text(folder / "log.lammps"), "this job's log.lammps")
    for p in sorted(folder.glob("*.bibtex")):
        from_bibtex(c, _text(p), f"listed by ORCA in {p.name}")
    return c


def write_job(project, folder: Path, title: str = "", extra: Citations | None = None) -> Path | None:
    """``folder``/citations.bib for one job or bundle. Never fails the job: a problem here only skips the file."""
    folder = Path(folder)
    try:
        c = for_job(project, folder, extra)
        if not len(c):
            return None
        return write(folder / "citations.bib", c, title or f"the job {folder.name}")
    except Exception:
        return None


def level_refs(level: str) -> list[tuple[str, str]]:
    """The method papers for a QM level MolForge names (ORCA's own .bibtex lists the rest once the job has run)."""
    u = str(level).upper().replace(" ", "")
    out = []
    if "HF-3C" in u:
        out.append(("hf3c", "the HF-3c level"))
    if "R2SCAN-3C" in u:
        out.append(("r2scan3c", "the r2SCAN-3c level"))
    if "XTB2" in u or "GFN2" in u:
        out += [("xtb", "GFN2-xTB through ORCA"), ("gfn2", "the GFN2-xTB level")]
    return out


def of(*refs_and_reasons: tuple[str, str]) -> Citations:
    """A Citations of fixed entries (for a QM or fine-tune bundle whose program is known before it runs)."""
    c = Citations()
    for ref, reason in refs_and_reasons:
        c.add(ref, reason)
    return c
