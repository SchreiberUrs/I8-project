# Conditional positive Gram-jet maps

`REBUILD-POSITIVE-JETS.py` freshly reconstructs the homogeneous first and second relative-jet maps over Q. Modular elimination is used to choose highest-weight pivots; the lifted basis is checked against every raising operator over Q. The resulting rational kernel dimensions attain the modular upper bounds. The final rotation kernels and Casimir projector are rational calculations.

For the first jet, the four angular-three coordinates, in exterior degrees 6,10,14,18, have contact image

    (-1, -5/56, 5/56, 1).

Reflection gives coordinates (u,v,-v,-u), so the surviving conditional test is v-5u/56. The actual odd contact B is nonzero: a fresh integer determinant calculation gives 344298720 before chirality exchange and -344298720 after exchange, with difference 688597440. A detector shift by physical spin rows leaves the read unchanged.

For the next scalar comparison, the ten-dimensional weight-eight scalar family has a rotation matrix of rank nine and a one-dimensional kernel. Its relevant three coordinates are

    (1/1120, -1/120960, 1/1120).

Reflection identifies them as (x,y,x), and the conditional test is x+108y. This combination accounts for the change in the remaining angular-four value when the preceding angular-six value is adjusted with the same contact; it does not create two independent knobs.

These are triangular tests after the preceding leading values and corrections have been fixed in a common presentation. Their actual inhomogeneous values, including the changes induced by the leading correction and by all lower choices, have not been evaluated. Testing arbitrary raw source derivatives against these rows would skip that compatibility. The receipt is `POSITIVE-JET-MAPS.json`; it is not a complete J7 matrix or a source jet.
