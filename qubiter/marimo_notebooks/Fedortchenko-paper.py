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
    ## Teleportation experiment from paper by Fedortchenko

    This notebook uses Qubiter to illustrate a pedagogical Teleportation
    experiment performed by S. Fedortchencko on IBM Quantum Experience,
    and described by him in the paper

    >https://arxiv.org/abs/1607.02398

    $$\newcommand{\bra}[1]{\left\langle{#1}\right|}$$
    $$\newcommand{\ket}[1]{\left|{#1}\right\rangle}$$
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


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Number of qubits is 3.
    Note that we use "bit" for both qbits and cbits
    """)


@app.cell
def _():
    num_qbits = 3
    return (num_qbits,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Use a trivial circuit embedder that embeds 3 qubits into same 3 qubits
    """)


@app.cell
def _(CktEmbedder, num_qbits):
    emb = CktEmbedder(num_qbits, num_qbits)
    return (emb,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Open a writer, tell it where to write to.
    We will use zero bit last (ZL) convention
    """)


@app.cell
def _(SEO_writer, emb):
    file_prefix = 'teleportation-fedor'
    wr = SEO_writer(file_prefix, emb)
    return file_prefix, wr


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Write partial circuit that creates
    a state at qbit 0 that will be teleported to qbit 2.
    """)


@app.cell
def _(OneQubitGate, SEO_simulator, StateVec, file_prefix, np, num_qbits, wr):
    z_axis = 3
    def init_ckt(wr):
        wr.write_one_qbit_gate(0, OneQubitGate.had2)  # H(0)
        wr.write_one_qbit_gate(0, OneQubitGate.rot_ax, [-np.pi/8, z_axis])  # T(0)
        wr.write_one_qbit_gate(0, OneQubitGate.had2)  # H(0)
        wr.write_one_qbit_gate(0, OneQubitGate.rot_ax, [-np.pi/4, z_axis])  # S(0)
    init_ckt(wr)
    wr.close_files()

    init_st_vec = StateVec.get_standard_basis_st_vec([0, 0, 0])
    sim = SEO_simulator(file_prefix, num_qbits, init_st_vec)
    StateVec.describe_st_vec_dict(sim.cur_st_vec_dict, print_st_vec=True)
    return (init_ckt,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Now run the whole circuit.
    If you want to see the state vector after only first n gates,
    where n is less than total number of gates, just
    comment out all gates from n+1 to the final one. You can comment
    multiple lines with control-slash applied to a selected block.
    control-slash also uncomments a selected, commented block.
    """)


@app.cell
def _(
    Controls,
    OneQubitGate,
    SEO_simulator,
    SEO_writer,
    StateVec,
    emb,
    file_prefix,
    init_ckt,
    num_qbits,
):
    wr_1 = SEO_writer(file_prefix, emb)
    init_ckt(wr_1)
    wr_1.write_one_qbit_gate(2, OneQubitGate.had2)  # H(2)
    control_pos = 2
    target_pos = 1
    trols = Controls.new_single_trol(num_qbits, control_pos, kind=True)
    wr_1.write_controlled_one_qbit_gate(target_pos, trols, OneQubitGate.sigx)
    control_pos = 0
    target_pos = 1
    trols = Controls.new_single_trol(num_qbits, control_pos, kind=True)
    wr_1.write_controlled_one_qbit_gate(target_pos, trols, OneQubitGate.sigx)
    wr_1.write_one_qbit_gate(0, OneQubitGate.had2)
    wr_1.write_MEAS(tar_bit_pos=0, kind=0)
    wr_1.write_MEAS(tar_bit_pos=1, kind=0)
    wr_1.close_files()  # H(0)
    init_st_vec_1 = StateVec.get_standard_basis_st_vec([0, 0, 0])
    sim_1 = SEO_simulator(file_prefix, num_qbits, init_st_vec_1)
    StateVec.describe_st_vec_dict(sim_1.cur_st_vec_dict, print_st_vec=True)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Look in files
    * <a href="../io_folder/teleportation-fedor_3_eng.txt">../io_folder/teleportation-fedor_3_eng.txt</a>
    * <a href="../io_folder/teleportation-fedor_3_ZLpic.txt">../io_folder/teleportation-fedor_3_ZLpic.txt</a>

    to see the quantum circuit that was generated
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    If you do the algebra, the final state vector should be

    $
    \begin{array}{c}\ket{0}\\ \ket{0} \\ (\frac{cc}{2} \ket{0} + \frac{ss}{2}\ket{1}\end{array}+
    \begin{array}{c}\ket{0} \\ \ket{1} \\ (\frac{cc}{2} \ket{0} + \frac{ss}{2}\ket{1})\end{array}+
    \begin{array}{c}\ket{1} \\ \ket{0} \\ (\frac{cc}{2} \ket{0} - \frac{ss}{2}\ket{1})\end{array}+
    \begin{array}{c}\ket{1} \\ \ket{1} \\ (\frac{-ss}{2} \ket{0} + \frac{cc}{2}\ket{1})\end{array}
    $

    where cc = cos(\pi/8) and ss = sin(\pi/8), and where the
    first, second,
    third
    row corresponds to qubit 0, 1, 2
    """)


if __name__ == "__main__":
    app.run()
