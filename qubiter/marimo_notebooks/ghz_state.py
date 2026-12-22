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
    # GHZ state
    $\newcommand{\bra}[1]{\left\langle{#1}\right|}$
    $\newcommand{\ket}[1]{\left|{#1}\right\rangle}$

    The purpose of this notebook is to simulate the GHZ experiment
    described in the IBM Quantum Experience tutorial in the section
    entitled

    >Multiple Qubits, Gates, and Entangled States/GHZ states

    If you understand our "Bell_and_CHSH_inequalities" notebook,
    this notebook uses very similar math.

    It uses the following results whose proofs use techniques already covered
    in our "Bell_and_CHSH_inequalities" notebook

    $\bra{ b_X} = \bra{ b_Z} H$

    $\bra{ b_Y} = \bra{ b_Z}  H S^\dagger$

    for $b=0, 1$.

    $\bra{\psi} \sigma_A(0) \sigma_B(1) \sigma_C(2)\ket{\psi} = \sum_{b_0 + b_1 + b_2 = 0, 2} Prob(b_0, b_1, b_2) - \sum_{b_0 + b_1 + b_2 = 1, 3} Prob(b_0, b_1, b_2)$
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Requires the qubiter package to be installed (e.g. `pip install -e .`
    from the repo root, ideally inside a venv — see PORTING_NOTES.md).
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
    def write_ghz_plus(file_prefix, ghz_only=True, meas=None):
        num_qbits = 3
        z_axis = 3
        emb = CktEmbedder(num_qbits, num_qbits)
        print('-------------------', file_prefix)
        wr = SEO_writer(file_prefix, emb)
        wr.write_one_qbit_gate(0, OneQubitGate.had2)
        wr.write_one_qbit_gate(1, OneQubitGate.had2)
        wr.write_one_qbit_gate(2, OneQubitGate.sigx)

        control_pos = 0
        target_pos = 2
        trols = Controls.new_single_trol(num_qbits, control_pos, kind=True)
        wr.write_controlled_one_qbit_gate(
            target_pos, trols, OneQubitGate.sigx)

        control_pos = 1
        target_pos = 2
        trols = Controls.new_single_trol(num_qbits, control_pos, kind=True)
        wr.write_controlled_one_qbit_gate(
            target_pos, trols, OneQubitGate.sigx)

        wr.write_one_qbit_gate(0, OneQubitGate.had2)
        wr.write_one_qbit_gate(1, OneQubitGate.had2)
        wr.write_one_qbit_gate(2, OneQubitGate.had2)

        if not ghz_only:
            for pos in range(3):
                m = meas[pos]
                if m == 1:
                    wr.write_one_qbit_gate(pos, OneQubitGate.had2)
                elif m == 2:
                    wr.write_one_qbit_gate(pos,
                        OneQubitGate.rot_ax, [np.pi/4, z_axis])  # S^\dagger(pos)
                    wr.write_one_qbit_gate(pos, OneQubitGate.had2)
                else:
                    assert False
        wr.close_files()
        wr.print_pic_file(jup=True)
        init_st_vec = StateVec.get_standard_basis_st_vec([0, 0, 0])
        sim = SEO_simulator(file_prefix, num_qbits, init_st_vec)
        StateVec.describe_st_vec_dict(sim.cur_st_vec_dict, print_st_vec=True, do_pp=True,
                            omit_zero_amps=True, show_pp_probs=True)
        fin_st_vec = sim.cur_st_vec_dict["pure"]
        print('Prob(bit0=i, bit1=j, bit2=k) for i,j,k,=0,1:')
        prob_arr = np.abs(fin_st_vec.arr)**2
        print(prob_arr)
        mean = prob_arr[0, 0, 0]  \
                + prob_arr[0, 1, 1] \
                + prob_arr[1, 0, 1] \
                + prob_arr[1, 1, 0] \
                - prob_arr[1, 1, 1] \
                - prob_arr[0, 0, 1] \
                - prob_arr[1, 0, 0] \
                - prob_arr[0, 1, 0]
        print('mean=', mean)
        return mean

    return (write_ghz_plus,)


@app.cell
def _(write_ghz_plus):
    # sigz(0)sigz(1)sigz(2) measurement
    file_prefix = 'ghz_zzz_meas'
    mean_zzz = write_ghz_plus(file_prefix, ghz_only=True)


@app.cell
def _(write_ghz_plus):
    # sigy(0)sigy(1)sigx(2) measurement
    file_prefix_1 = 'ghz_yyx_meas'
    mean_yyx = write_ghz_plus(file_prefix_1, ghz_only=False, meas=[2, 2, 1])
    return (mean_yyx,)


@app.cell
def _(write_ghz_plus):
    # sigy(0)sigx(1)sigy(2) measurement
    file_prefix_2 = 'ghz_yxy_meas'
    mean_yxy = write_ghz_plus(file_prefix_2, ghz_only=False, meas=[2, 1, 2])
    return (mean_yxy,)


@app.cell
def _(write_ghz_plus):
    # sigx(0)sigy(1)sigy(2) measurement
    file_prefix_3 = 'ghz_xyy_meas'
    mean_xyy = write_ghz_plus(file_prefix_3, ghz_only=False, meas=[1, 2, 2])
    return (mean_xyy,)


@app.cell
def _(write_ghz_plus):
    # sigx(0)sigx(1)sigx(2) measurement
    file_prefix_4 = 'ghz_xxx_meas'
    mean_xxx = write_ghz_plus(file_prefix_4, ghz_only=False, meas=[1, 1, 1])
    return (mean_xxx,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Let

    $mean\_abc = \bra{\psi} \sigma_A(0) \sigma_B(1)\sigma_C(2)\ket{\psi}$

    where

    $\ket{\psi} = \frac{1}{\sqrt{2}}(\ket{000} + \ket{111})$

    We expect

    $mean\_yyx = mean\_yxy = mean\_xyy = 1$

    and

    $mean\_xxx=-1$.

    This could never happen classically.
    """)


@app.cell
def _(mean_xxx, mean_xyy, mean_yxy, mean_yyx):
    print('-----------------------')
    print('mean_yyx =', mean_yyx)
    print('mean_yxy =', mean_yxy)
    print('mean_xyy =', mean_xyy)
    print('mean_xxx =', mean_xxx)


if __name__ == "__main__":
    app.run()
