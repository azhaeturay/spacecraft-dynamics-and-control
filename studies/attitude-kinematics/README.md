# Attitude Kinematics & Quaternion Utilities

These studies implement and verify spacecraft attitude representations using direction cosine matrices (DCMs), Euler angles, and unit quaternions. The objective is to obtain consistent coordinate transformations across different mathematical representations, with particular attention to rotation order, quaternion conventions, and numerical accuracy.

## Run the studies

From the repository root in a fresh MATLAB session, run:

```matlab
setup_spacecraft();
compose_frame_rotations
check_dcm_conversion
test_attitude_utilities
```

These commands require only base MATLAB. For the additional comparison using Aerospace Toolbox and quaternion object support, run:

```matlab
compare_attitude_representations
```

The study scripts clear the workspace and close existing figures. The final comparison generates a figure and exports it to `results/attitude_representations.pdf`.

## Frame and quaternion conventions

The implementations use passive frame transformations: vector components change reference frames without physically rotating the underlying vector. For DCMs and attitude quaternions, the left superscript denotes the destination frame and the right superscript denotes the source frame. A left subscript on a vector denotes the frame in which its components are expressed.

```math
{}_{B}\mathbf v = {}^{B}C^{A}{}_{A}\mathbf v
```

The corresponding attitude quaternion uses the scalar-last convention:

```math
{}^{B}q^{A}=
\begin{bmatrix}
q_1\\q_2\\q_3\\q_4
\end{bmatrix}
=
\begin{bmatrix}
\mathbf q_v\\q_4
\end{bmatrix},
\qquad \|q\|_2=1.
```

Here, the vector part and scalar part represent a rotation of angle θ about a unit axis:

```math
\mathbf q_v=\hat{\mathbf e}\sin(\theta/2),
\qquad q_4=\cos(\theta/2).
```

The Aerospace Toolbox interfaces used in the comparison study instead use scalar-first ordering. Local helper functions explicitly reorder the quaternion components before comparing representations.

## 1. Successive frame rotations

[compose_frame_rotations.m](compose_frame_rotations.m) verifies the composition of two successive rotations: 90° about the original z-axis (A to B), followed by 45° about the new x-axis (B to C).

The equivalent DCM composition is

```math
{}^{C}C^{A}={}^{C}C^{B}{}^{B}C^{A}.
```

The corresponding quaternion composition, using the passive quaternion product implemented in this repository, is

```math
{}^{C}q^{A}={}^{C}q^{B}\otimes{}^{B}q^{A}.
```

The [C_q_A.m](../../utilities/C_q_A.m) utility implements this product directly through a 4 × 4 multiplication matrix. If the vector and scalar components of the B-to-C quaternion are denoted by p and s, respectively,

```math
{}^{C}q^{A}=
\begin{bmatrix}
sI_3-[\mathbf p]_{\times} & \mathbf p\\
-\mathbf p^T & s
\end{bmatrix}
{}^{B}q^{A}.
```

The skew-symmetric matrix represents the cross-product operator. The negative sign in the upper-left block is specific to the passive product convention used here.

The script compares the computed quaternion with the rounded analytical reference:

```math
{}^{C}q^{A}\approx
\begin{bmatrix}
0.27059805\\
0.27059805\\
0.65328148\\
0.65328148
\end{bmatrix}.
```

It reports the quaternion error norm and unit norm, and prints a pass/fail message based on the error tolerance.

## 2. DCM-to-quaternion conversion and reconstruction

[check_dcm_conversion.m](check_dcm_conversion.m) constructs the same two successive rotations using elementary DCMs, then converts the combined DCM to a quaternion using [DCM_to_quaternion.m](../../utilities/DCM_to_quaternion.m).

For a proper rotation matrix, the squared quaternion components are obtained from the diagonal elements:

```math
\begin{bmatrix}
q_1^2\\q_2^2\\q_3^2\\q_4^2
\end{bmatrix}
=
\frac14
\begin{bmatrix}
1+C_{11}-C_{22}-C_{33}\\
1-C_{11}+C_{22}-C_{33}\\
1-C_{11}-C_{22}+C_{33}\\
1+C_{11}+C_{22}+C_{33}
\end{bmatrix}.
```

The utility selects the largest squared component and computes the remaining three from the off-diagonal elements. This avoids dividing by a near-zero quaternion component, including the scalar component near 180° rotations. The resulting quaternion is normalized, and its sign is selected so that the scalar component is nonnegative when possible.

The converted quaternion is used to reconstruct the DCM with [quaternion_to_DCM.m](../../utilities/quaternion_to_DCM.m):

```math
{}^{B}C^{A}=
(q_4^2-\mathbf q_v^T\mathbf q_v)I_3
-2q_4[\mathbf q_v]_{\times}
+2\mathbf q_v\mathbf q_v^T.
```

The reconstructed matrix is compared with the original using the Frobenius norm. Because opposite-sign unit quaternions represent the same physical attitude, the quaternion comparison uses a sign-invariant error:

```math
e_q=\min\left(\|q-q_{\mathrm{ref}}\|_2,\|q+q_{\mathrm{ref}}\|_2\right).
```

## 3. Attitude representation comparison

[compare_attitude_representations.m](compare_attitude_representations.m) extends the verification to a 3-2-1 (ZYX) Euler rotation sequence using roll = 5°, pitch = −3°, and yaw = 4°.

The script:

- Constructs the passive LVLH-to-body DCM manually and independently using `angle2dcm`.
- Recovers the original Euler angles from the DCM.
- Converts between scalar-first and scalar-last quaternion representations.
- Compares Aerospace Toolbox quaternion functions with the quaternion object representation, accounting for quaternion sign ambiguity.
- Reconstructs the DCM from the quaternion and checks the round-trip error.
- Transforms the LVLH nadir vector into body coordinates using both DCM multiplication and quaternion rotation.

For the LVLH nadir vector,

```math
{}_{L}\hat{\mathbf o}_3=
\begin{bmatrix}
0\\
0\\
1
\end{bmatrix},
\qquad
{}_{B}\mathbf c_3={}^{B}C^{L}{}_{L}\hat{\mathbf o}_3.
```

The angle between the two resulting body-frame vectors measures agreement between the transformation methods. The generated figure shows the DCM components and compares the nadir vector components from both methods.

## 4. Numerical verification

| Check | Recorded result or criterion |
|---|---|
| DCM reconstruction error | 3.0657 × 10⁻¹⁶ (Frobenius norm, recorded reference run) |
| Successive quaternion composition | Error norm below 10⁻⁶ against the rounded analytical reference |
| DCM conversion | Quaternion and DCM reconstruction errors below 10⁻¹⁰ |
| Toolbox quaternion checks | Unit norm, DCM round-trip, object DCM and ordering-helper errors below 10⁻¹² |
| Nadir vector agreement | Angular difference below 10⁻¹⁰° |
| Automated utility checks | Identity, three principal-axis half turns, quaternion sign equivalence and noncommuting composition |

The DCM reconstruction error is a measured result; the other numerical bounds in the table are the pass criteria implemented in the scripts, not additional measured error values. The manual-versus-toolbox DCM and sign-aligned quaternion differences are also printed by the comparison script.

[test_attitude_utilities.m](../../verification/test_attitude_utilities.m) exercises all four largest-component conversion branches, verifies the unit quaternion norm and identity/half-turn cases, and checks composition against DCM multiplication. Its assertions stop execution if a test fails.

The studies and utility tests were executed in MATLAB R2026a Update 5. See the [verification record](../../verification/README.md) for the recorded results and reproduction notes.

## Reusable utilities

| Function | Input | Output |
|---|---|---|
| [C_q_A](../../utilities/C_q_A.m) | Two unit quaternions ordered A to B, B to C | 4 × 1 composite quaternion A to C |
| [DCM_to_quaternion](../../utilities/DCM_to_quaternion.m) | Proper 3 × 3 DCM mapping A components to B | Normalized 4 × 1 quaternion |
| [quaternion_to_DCM](../../utilities/quaternion_to_DCM.m) | Scalar-last quaternion representing the A-to-B rotation | Passive 3 × 3 DCM mapping A components to B |

These utilities use base MATLAB and assume valid nonzero quaternion or proper-DCM inputs. Quaternion composition assumes unit quaternions. The reference tests cover representative rotations.
