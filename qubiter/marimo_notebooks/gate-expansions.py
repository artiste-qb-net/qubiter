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
    # Gate Expansions

    This notebook is intended to illustrate various gate expansions.
    Qubiter allows one to write on a single line in an English file
    many types of U(2) matrices with 0, 1, or more controls attached to it. However, there are well known identities for expanding such gates into
    a sequence of (1) single qubit rotations and (2) CNOTs with a single control.
    This is useful because most quantum computers (for example, IBM Quantum Experience)
    can only perform (1) and (2). Expansions into (1) and (2)
    can be performed automatically by Qubiter. Here is how.

    The expansions used by Qubiter
    were all discovered long ago. They can all be
    found in the following 1995 quantum computing paper:

    https://arxiv.org/abs/quant-ph/9503016
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Requires the qubiter package to be installed (e.g. `pip install -e .` from the repo root, ideally inside a venv — see PORTING_NOTES.md).
    """)


@app.cell
def _():
    from qubiter.CGateExpander import CGateExpander
    from qubiter.SEO_writer import SEO_writer
    from qubiter.CktEmbedder import CktEmbedder
    from qubiter.Controls import Controls
    from qubiter.OneQubitGate import OneQubitGate
    from qubiter.SEO_reader import SEO_reader
    import numpy as np

    return (
        CGateExpander,
        CktEmbedder,
        Controls,
        OneQubitGate,
        SEO_reader,
        SEO_writer,
        np,
    )


@app.cell
def _(CktEmbedder, Controls, SEO_writer):
    file_prefix = 'expansions_examples'
    num_qbits = 3
    emb = CktEmbedder(num_qbits, num_qbits, range(num_qbits))
    wr = SEO_writer(file_prefix, emb)

    trols1 = Controls(num_qbits)
    trols1.bit_pos_to_kind = {0: True}
    trols1.refresh_lists()

    trols2 = Controls(num_qbits)
    trols2.bit_pos_to_kind = {0: True, 1: False}
    trols2.refresh_lists()
    return file_prefix, num_qbits, trols1, trols2, wr


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Write simple CNOT ( $\sigma_X(1)^{n(0)}$ )
    """)


@app.cell
def _(OneQubitGate, trols1, wr):
    wr.write_NOTA('simple cnot ( sigx(1)^n(0) )')
    wr.write_controlled_one_qbit_gate(1, trols1, OneQubitGate.sigx)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Write controlled sigy ( $\sigma_Y(1)^{n(0)}$ )
    """)


@app.cell
def _(OneQubitGate, trols1, wr):
    wr.write_NOTA('controlled sigy ( sigy(1)^n(0) )')
    wr.write_controlled_one_qbit_gate(1, trols1, OneQubitGate.sigy)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Let $R = e^{i (\theta_X \sigma_X + \theta_Y \sigma_Y + \theta_Z \sigma_Z )}$.

    Write controlled Y,Z rotation ( $R(1)^{n(0)}$ with $\theta_X = 0$ )
    """)


@app.cell
def _(OneQubitGate, np, trols1, wr):
    # let exp(i*(radx*sigx + rady*sigy + radz*sigz)
    wr.write_NOTA('controlled Y,Z rotation ( rot(1)^n(0) with radx = 0 )')
    wr.write_controlled_one_qbit_gate(1, trols1, OneQubitGate.rot,
                                     [0.0, np.pi/3, np.pi/4])


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Write controlled rotation ( $R(1)^{n(0)}$ )
    """)


@app.cell
def _(OneQubitGate, np, trols1, wr):
    wr.write_NOTA('controlled rotation ( rot(1)^n(0) )')
    wr.write_controlled_one_qbit_gate(1, trols1, OneQubitGate.rot,
                                     [np.pi/5, np.pi/3, np.pi/4])


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Write 2-controlled not ( $\sigma_X(2)^{\overline{n}(1)n(0)}$ )
    """)


@app.cell
def _(OneQubitGate, trols2, wr):
    wr.write_NOTA('2-controlled not ( sigx(2)^(nbar(1)n(0)) )')
    wr.write_controlled_one_qbit_gate(2, trols2, OneQubitGate.sigx)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Write swap of 0 and 1 ( $E(0, 1)$ )
    """)


@app.cell
def _(wr):
    wr.write_NOTA('swap of 0 and 1')
    wr.write_qbit_swap(0, 1)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Write swap of 1 and 2 controlled by 0 ( $E(1, 2)^{n(0)}$ )
    """)


@app.cell
def _(trols1, wr):
    wr.write_NOTA('swap of 1 and 2 controlled by 0')
    wr.write_controlled_qbit_swap(1, 2, trols1)


@app.cell
def _(wr):
    wr.close_files()


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Look at

    * <a href="../io_folder/expansions_examples_3_eng.txt">../io_folder/expansions_examples_3_eng.txt</a>
    * <a href="../io_folder/expansions_examples_3_ZLpic.txt">../io_folder/expansions_examples_3_ZLpic.txt</a>

    to see the quantum circuit that was generated.
    Let's print the Picture file
    """)


@app.cell
def _(wr):
    wr.print_pic_file(jup=True)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    One can create new English and Picture files
    from those we just created simply
    by creating an object of the CGateExpander class.
    The new files contain an expansion of every line of the old files.
    """)


@app.cell
def _(CGateExpander, file_prefix, num_qbits):
    ex = CGateExpander(file_prefix, num_qbits)
    return (ex,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Look at

    * <a href="../io_folder/expansions_examples_X1_3_eng.txt">../io_folder/expansions_examples_X1_3_eng.txt</a>
    * <a href="../io_folder/expansions_examples_X1_3_ZLpic.txt">../io_folder/expansions_examples_X1_3_ZLpic.txt</a>

    to see the new expanded quantum circuit that was generated. (Note that
    the new files have the same names as the old ones except that an "_X1" has been
    added to the names of the old files).
    Let's print the new Picture file
    """)


@app.cell
def _(ex):
    ex.wr.print_pic_file(jup=True)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    One can count the number of CNOTs in the newly created file by simply creating an object of class
    SEO_reader and printing the log file that this creates.
    """)


@app.cell
def _(SEO_reader, file_prefix, num_qbits):
    rdr = SEO_reader(file_prefix + '_X1', num_qbits, write_log=True)
    rdr.print_log_file()


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    If a quantum circuit contains only qubit rotations and
    CNOTs, then its number of CNOTs is a measure of the time
    complexity of the circuit. Some would say it's even
    a measure of TIME. That's because single qubit rotations
    are simple in the sense that they act on a single qubit,
    whereas CNOTs are much less trivial because they
    represent two body interactions.
    """)


if __name__ == "__main__":
    app.run()
