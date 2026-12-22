import marimo

__generated_with = "0.26.1"
app = marimo.App()


@app.cell
def _():
    import marimo as mo

    return (mo,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Bell and CHSH inequalities
    $\newcommand{\bra}[1]{\left\langle{#1}\right|}$
    $\newcommand{\ket}[1]{\left|{#1}\right\rangle}$

    The purpose of this notebook is to simulate the CHSH experiment
    described in the IBM Quantum Experience tutorial in the section
    entitled

    >Multiple Qubits, Gates, and Entangled States/Entanglement and Bell Tests
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Requires the qubiter package to be installed (e.g. `pip install -e .` from the repo root, ideally inside a venv — see PORTING_NOTES.md).
    """)


@app.cell
def _():
    from qubiter.SEO_writer import SEO_writer
    from qubiter.SEO_simulator import SEO_simulator
    from qubiter.StateVec import StateVec
    from qubiter.CktEmbedder import CktEmbedder
    from qubiter.Controls import Controls
    from qubiter.OneQubitGate import OneQubitGate
    import numpy as np

    return CktEmbedder, Controls, OneQubitGate, SEO_simulator, SEO_writer, StateVec, np


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    First, we define matrices $S, T, H, \sigma_X, \sigma_Y, \sigma_Z, I_2$.
    We will denote the Pauli matrices by $\sigma_X, \sigma_Y, \sigma_Z$

    Recal that

    $S = diag(1, i) = e^{i \frac{\pi}{4}} e^{-i \frac{\pi}{4} \sigma_Z}$

    $T = diag(1, e^{i \frac{\pi}{4}}) = e^{i \frac{\pi}{8}} e^{-i \frac{\pi}{8} \sigma_Z}$

    $H = \frac{1}{\sqrt{2}}(\sigma_Z + \sigma_X)$

    $H^2 = 1$

    $H\sigma_X H = \sigma_Z$
    """)


@app.cell
def _(np):
    smat = np.matrix([[1, 0], [0, 1j]])
    tmat = np.matrix([[1, 0], [0, np.exp(1j*np.pi/4)]])
    had = np.matrix([[1, 1], [1, -1]])/np.sqrt(2)
    sigx = np.matrix([[0, 1], [1, 0]])
    sigy = np.matrix([[0, -1j], [1j, 0]])
    sigz = np.matrix([[1, 0], [0, -1]])
    id2 = np.matrix([[1, 0], [0, 1]])
    return had, id2, sigx, sigy, sigz, smat, tmat


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Define $\sigma_{n} = \hat{n}\cdot\vec{\sigma}$
    for any 3dim unit vector $\hat{n}$.

    Recall that

    $\sigma_Z\ket{0_Z} = \ket{0_Z}$

    $\sigma_Z\ket{1_Z} = -\ket{1_Z}$,

    or, more succinctly,

    $\sigma_Z\ket{b_Z} = (-1)^b\ket{b_Z}$

    for $b=0,1$.

    Likewise,

    $\sigma_n\ket{b_n} = (-1)^b\ket{b_n}$

    for any 3dim unit vector $\hat{n}$ and $b=0, 1$.

    One can show by Taylor expansion that

    $e^{i\theta \sigma_n} = \cos(\theta) + i\sigma_n \sin(\theta)$
    """)


@app.cell
def _(id2, np, sigx, sigy, sigz):
    def exp_mat2(theta, vec4):
        # vec4 is 4 dimensional np.array. Zero component not used.
        unit_vec = np.array([0, vec4[1], vec4[2], vec4[3]])
        unit_vec = unit_vec/np.linalg.norm(unit_vec)

        mat = unit_vec[1]*sigx + unit_vec[2]*sigy + unit_vec[3]*sigz
        return np.cos(theta)*id2 + 1j*mat*np.sin(theta)

    return (exp_mat2,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Define

    $roty = e^{i  \frac{\pi}{8}\sigma_Y}$

    $\hat{w} = \frac{1}{\sqrt{2}}(\hat{x} + \hat{z})$

    $\hat{v} = \frac{1}{\sqrt{2}}(-\hat{x} + \hat{z})$

    $sigw = \sigma_W = \frac{1}{\sqrt{2}}(\sigma_X + \sigma_Z)$

    $sigv = \sigma_V = \frac{1}{\sqrt{2}}(-\sigma_X + \sigma_Z)$
    """)


@app.cell
def _(exp_mat2, np, sigx, sigz):
    roty = exp_mat2(np.pi/8, np.array([0, 0, 1, 0]))
    sigw = (sigx + sigz)/np.sqrt(2)
    sigv = (-sigx + sigz)/np.sqrt(2)
    return roty, sigv, sigw


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Check that

    $\sigma_W = e^{-i  \frac{\pi}{8}\sigma_Y}\sigma_Z e^{i  \frac{\pi}{8}\sigma_Y}$

    $\sigma_V = e^{i  \frac{\pi}{8}\sigma_Y}\sigma_Z e^{-i  \frac{\pi}{8}\sigma_Y}$
    """)


@app.cell
def _(np, roty, sigv, sigw, sigz):
    print(np.linalg.norm(sigw - roty.getH()*sigz*roty))
    print(np.linalg.norm(sigv - roty*sigz*roty.getH()))


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Check that

    $ e^{i  \frac{\pi}{8}\sigma_Y} = e^{-i \frac{\pi}{8}} S^\dagger H  T H S$
    """)


@app.cell
def _(had, np, roty, smat, tmat):
    roty1 = np.exp(-1j*np.pi/8)*smat.getH()*had*tmat*had*smat
    print(np.linalg.norm(roty - roty1))


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Therefore, (Note that $S$ and $\sigma_Z$ are both diagonal so they commute)

    $\sigma_W = (S^\dagger  H T^\dagger H S) \sigma_Z  (S^\dagger  H T H S)=
    (S^\dagger  H T^\dagger H ) \sigma_Z  (  H T H S)$

    $\sigma_V =
    (S^\dagger  H T H ) \sigma_Z  (  H T^\dagger H S)$

    Note that

    $\sigma_Z =\ket{0_Z}\bra{0_Z} - \ket{1_Z}\bra{1_Z} $

    so the same is true if we replace the $Z$ by $W$ or $V$ or any 3dim unit vector.

    Therefore,
    a W measurement $\bra{b_W}$ is related to a Z measurment $\bra{ b_Z}$ by

    $\bra{ b_W} = \bra{ b_Z} H T H S$

    Likewise,

    $\bra{ b_V} = \bra{ b_Z} H T^\dagger H S$

    for $b= 0, 1$
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Note that

    $\bra{\psi} \sigma_A(0) \sigma_B(1)\ket{\psi}
    =\bra{\psi}
    \begin{array}{c}
    (\ket{0_A}\bra{0_A} - \ket{1_A}\bra{1_A} )(0)
    \\
    (\ket{0_B}\bra{0_B}  - \ket{1_B}\bra{1_B})(1)
    \end{array}
    \ket{\psi}$

    so

    $\bra{\psi} \sigma_A(0) \sigma_B(1)\ket{\psi}
    = Prob(0, 0) + Prob(1, 1) - Prob(0, 1) - Prob(1, 0)$
    """)


@app.cell
def _(
    CktEmbedder,
    Controls,
    OneQubitGate,
    SEO_simulator,
    SEO_writer,
    StateVec,
    np,
):
    def write_bell_plus(file_prefix, bell_only=True, extra_had=False, t_herm=False):
        num_qbits = 2
        z_axis = 3
        emb = CktEmbedder(num_qbits, num_qbits)
        print('-------------------', file_prefix)
        wr = SEO_writer(file_prefix, emb)
        wr.write_one_qbit_gate(0, OneQubitGate.had2)

        control_pos = 0
        target_pos = 1
        trols = Controls.new_single_trol(num_qbits, control_pos, kind=True)
        wr.write_controlled_one_qbit_gate(
            target_pos, trols, OneQubitGate.sigx)

        if not bell_only:
            if extra_had:
                wr.write_one_qbit_gate(0, OneQubitGate.had2)  # H(0)

            wr.write_one_qbit_gate(1, OneQubitGate.rot_ax, [-np.pi/4, z_axis]) # S(1)
            wr.write_one_qbit_gate(1, OneQubitGate.had2)   # H(1)
            if t_herm:
                pm_one = -1
            else:
                pm_one = 1
            wr.write_one_qbit_gate(1, OneQubitGate.rot_ax,
                                  [-pm_one*np.pi/8, z_axis]) # T(1) if pm_one=1
            wr.write_one_qbit_gate(1, OneQubitGate.had2)   # H(1)
        wr.close_files()
        wr.print_pic_file(jup=True)
        init_st_vec = StateVec.get_standard_basis_st_vec([0, 0])
        sim = SEO_simulator(file_prefix, num_qbits, init_st_vec)
        StateVec.describe_st_vec_dict(sim.cur_st_vec_dict, print_st_vec=True, do_pp=True,
                            omit_zero_amps=True, show_pp_probs=True)
        fin_st_vec = sim.cur_st_vec_dict["pure"]
        print('Prob(bit0=j, bit1=k) for j,k=0,1:')
        prob_arr = np.abs(fin_st_vec.arr)**2
        print(prob_arr)
        mean = prob_arr[0, 0] \
               + prob_arr[1, 1] \
               - prob_arr[0, 1] \
               - prob_arr[1, 0]
        print('mean=', mean)
        return mean

    return (write_bell_plus,)


@app.cell
def _(write_bell_plus):
    # sigz(0)sigz(1) measurement
    file_prefix = 'bell_zz_meas'
    mean_zz = write_bell_plus(file_prefix, bell_only=True)


@app.cell
def _(write_bell_plus):
    # sigz(0)sigw(1) measurement
    file_prefix_1 = 'bell_zw_meas'
    mean_zw = write_bell_plus(file_prefix_1, bell_only=False, extra_had=False, t_herm=False)
    return (mean_zw,)


@app.cell
def _(write_bell_plus):
    # sigz(0)sigv(1) measurement
    file_prefix_2 = 'bell_zv_meas'
    mean_zv = write_bell_plus(file_prefix_2, bell_only=False, extra_had=False, t_herm=True)
    return (mean_zv,)


@app.cell
def _(write_bell_plus):
    # sigx(0)sigw(1) measurement
    file_prefix_3 = 'bell_xw_meas'
    mean_xw = write_bell_plus(file_prefix_3, bell_only=False, extra_had=True, t_herm=False)
    return (mean_xw,)


@app.cell
def _(write_bell_plus):
    # sigx(0)sigv(1) measurement
    file_prefix_4 = 'bell_xv_meas'
    mean_xv = write_bell_plus(file_prefix_4, bell_only=False, extra_had=True, t_herm=True)
    return (mean_xv,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Let

    $mean\_ab = \bra{\psi} \sigma_A(0) \sigma_B(1)\ket{\psi}$

    where

    $\ket{\psi} = \frac{1}{\sqrt{2}}(\ket{00}+ \ket{11})$

    Ckeck that

    $C = mean\_zw + mean\_zv + mean\_xw - mean\_xv = 2\sqrt{2}$

    The classical analogue of $C$ satisfies $|C| \leq 2$
    """)


@app.cell
def _(mean_xv, mean_xw, mean_zv, mean_zw, np):
    print('-----------------------')
    print('mean_zw + mean_zv + mean_xw - mean_xv - 2*np.sqrt(2)=',
          mean_zw + mean_zv + mean_xw - mean_xv - 2*np.sqrt(2))


if __name__ == "__main__":
    app.run()
