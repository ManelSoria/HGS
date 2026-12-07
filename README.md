# HGS

This module aims to provide an **open source** and **comprehensive** approach to combustion
problems and further isentropic expansion using the *<span style="color:Aquamarine">NASA polynomials*
To do it, this module is separated into 3 parts: the [thermodynamic properties](#prop),
the [Algorithms](#alg) and [Other functionalities](#other).


The original script is developed/maintained by 
[C. Fuster](https://www.linkedin.com/in/caleb-fuster-b6a566182/), 
[M. Soria](https://directori.upc.edu/directori/dadesPersona.jsp?id=1003031), 
[A. Miró](https://directori.upc.edu/directori/dadesPersona.jsp?id=1126813), et all.

<span style="color:Aquamarine">NASA polynomials</span> are downloaded from [Burcat mirrors link](http://garfield.chem.elte.hu/Burcat/THERM.DAT)
check his [documentation](http://garfield.chem.elte.hu/Burcat/Archives/2005.pdf).

[Project documentation](https://manelsoria.github.io/HGS/) includes installation, worked examples and the MATLAB and Python API correspondence. [Documentation source](docs/source/index.rst).



---
<h2 id="prop"> Thermodynamic properties </h2>

Thermodynamic properties are accessible  using 
<span style="color:tomato">*HGSsingle()*</span> or <span style="color:tomato">*HGSprop()*</span>
(see their own documentation using **<span style="color:grey">help()</span>**)


See the [API reference](docs/source/api.rst).



---
<h2 id="alg"> Algorithms </h2>

This module includes an equilibrium algorithm (<span style="color:tomato">*HGSeq()*</span>), 
combustion algorithm (<span style="color:tomato">*HGStp()*</span>) and 
isentropic expansion algorithm (<span style="color:tomato">*HGSisentropic()*</span>)
(see their own documentation using <span style="color:grey">**help()**</span>)


See the [API reference](docs/source/api.rst).

---
<h2 id="other"> Other functionalities</h2>

This module includes other functionalities to facilitate the user life. 
You can:

Update the database:

```Matlab
HGSresetDataBase
```

Create/Erase your own mixtures:

```Matlab

HGSaddMixture('ExampleMixture', {'O2','N2'}, [20,80])
HGSsubtMixture('ExampleMixture')
```

And search and print info from a species:

```Matlab
HGSfind('CO2')
HGSprintInfo('CO2')
```
