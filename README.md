# Laminate calculator

A small Python tool that predicts how a fibre-reinforced composite laminate behaves. Give it the ply properties and the stacking order, and it returns:

- the stiffness of the laminate (Ex, Ey, Gxy and Poisson's ratio)
- the A, B and D matrices
- the stresses in every ply, in the laminate and fibre directions
- the first ply to fail, using the Tsai-Wu criterion

It uses classical laminate theory and is written to be read, so students can follow each step in the code.

![Stress through the thickness of a quasi-isotropic laminate](stress_profile.png)

## Run it

You need Python 3.8 or later.

```
pip install -r requirements.txt
python example.py
```

Output:

```
T300/N5208 carbon/epoxy, [0/45/-45/90]s, 1.00 mm thick
Ex   =   69.7 GPa
Ey   =   69.7 GPa
Gxy  =   26.9 GPa
nuxy =  0.296
First ply to fail: ply 4 (90 degrees), at 2.76 times this load
```

## Use your own material

```python
from laminate import Laminate, Ply

my_ply = Ply("my material", E1=..., E2=..., G12=..., nu12=..., t=...,
             Xt=..., Xc=..., Yt=..., Yc=..., S=...)

laminate = Laminate(my_ply, "[0/90/0]")
print(laminate.stiffness())
print(laminate.first_failure(N=(50, 0, 0)))
```

Units are MPa, mm and N/mm. The five strengths (`Xt` to `S`) are needed only for the failure check.

## Is it correct?

Run `python test_laminate.py`. It checks the code against:

- the [0/30/-45] carbon/epoxy worked example in A. K. Kaw, *Mechanics of Composite Materials*
- cases with a known answer, such as a quasi-isotropic laminate, which must be equally stiff in x and y
- equilibrium: the ply stresses must add up to the applied force and moment

## Limits

- All plies have the same material and thickness.
- Plies are linear elastic, thin and perfectly bonded.
- Heat, moisture and delamination are not included.
- It finds the first ply failure, not the final strength of the laminate.

Use it for learning and early design. Do not use it alone for safety-critical parts.

## Author

Dr. Lijin Thomas, Assistant Professor of Mechanical Engineering, MITS Kochi
https://lijinthomas3.github.io

Released under the MIT License.
