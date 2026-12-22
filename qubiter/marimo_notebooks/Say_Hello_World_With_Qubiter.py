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
    ## Say "Hello World"  With Qubiter
    The purpose of this notebook is to illustrate how to use Qubiter to simulate ( i.e.,
    predict the outcome of) a simple quantum circuit with a few basic gates

    > Below, we won't always give the precise definition of each gate. You can find the
    precise analytical/numerical definition of all gates implemented by Qubiter in the document entitled `qubiter_rosetta_stone.pdf`  included with the Qubiter distribution.
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    $\newcommand{\bra}[1]{\left\langle{#1}\right|}$
    $\newcommand{\ket}[1]{\left|{#1}\right\rangle}$
    test: $\bra{\psi}M\ket{\phi}$
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Requires the qubiter package to be installed (e.g. `pip install -e .` from the repo root, ideally inside a venv — see PORTING_NOTES.md).
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Suppose you are anywhere in your home ~ directory, and qubiter has been installed somewhere accessible via the path environmental variable. You can find where qubiter is installed like this, in case you want to cd there.
    """)


@app.cell
def _():
    from qubiter.utilities_gen import find_path_to_qubiter
    # this method returns the absolute path to the py file where the method is defined
    path = find_path_to_qubiter()
    print(path)


@app.cell
def _():
    from qubiter.SEO_writer import SEO_writer
    from qubiter.SEO_simulator import SEO_simulator
    from qubiter.StateVec import StateVec
    from qubiter.SEO_MatrixProduct import SEO_MatrixProduct
    from qubiter.CktEmbedder import CktEmbedder
    from qubiter.Controls import Controls
    from qubiter.OneQubitGate import OneQubitGate
    from qubiter.SEO_reader import SEO_reader
    from qubiter.Plotter import Plotter
    import numpy as np

    return (
        CktEmbedder,
        Controls,
        OneQubitGate,
        Plotter,
        SEO_MatrixProduct,
        SEO_reader,
        SEO_simulator,
        SEO_writer,
        StateVec,
        np,
    )


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Sometimes, we use the word "bit" to denote both qbits (qubits, quantum bits) or cbits (classical bits).

     Number of qubits is 4.
    """)


@app.cell
def _():
    num_qbits = 4
    return (num_qbits,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Use a trivial circuit embedder that embeds 4 qubits into same 4 qubits.
    """)


@app.cell
def _(CktEmbedder, num_qbits):
    emb = CktEmbedder(num_qbits, num_qbits)
    return (emb,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Open a writer, tell it where to write to.
    We will use zero bit last (ZL) convention, which is the default for SEO_writer.
    """)


@app.cell
def _(SEO_writer, emb):
    file_prefix = 'hello_world_test'
    wr = SEO_writer(file_prefix, emb)
    return file_prefix, wr


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Write Pauli matrices $\sigma_X, \sigma_Y,\sigma_Z$ at position 2.
    """)


@app.cell
def _(wr):
    wr.write_X(2)
    wr.write_Y(2)
    wr.write_Z(2)

    # old way of doing it, still works
    # wr.write_one_qbit_gate(2, OneQubitGate.sigx)
    # wr.write_one_qbit_gate(2, OneQubitGate.sigy)
    # wr.write_one_qbit_gate(2, OneQubitGate.sigz)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Write 1 qubit Hadamard matrix at position 3.
    """)


@app.cell
def _(wr):
    wr.write_H(3)

    # old way of doing it, still works
    # wr.write_one_qbit_gate(3, OneQubitGate.had2)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Rotate qubit 2 by $\pi$ along directions x, y, z successively.

    > Note: We define $Ra(\theta) = exp(i\theta\sigma_a)$ for $a=X,Y,Z$. Others use
    $Ra(\theta) = exp(-i\frac{\theta}{2}\sigma_a)$ instead.

    > Note: $\theta$ in $Ra(\theta)$ is inserted in radians, but shows
    up in the English File in degrees.
    """)


@app.cell
def _(np, wr):
    wr.write_Rx(2, np.pi)
    wr.write_Ry(2, np.pi)
    wr.write_Rz(2, np.pi)

    # old way of doing it, still works dir=1,2,3
    # wr.write_one_qbit_gate(2, OneQubitGate.rot_ax,[np.pi, dir])


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Rotate qubit 1 along a non-axis direction $\hat{n}$ characterized by a list of 3 angles.
    $R(\theta_1, \theta_2, \theta_3) = \exp(i[\theta_1 \sigma_X +\theta_2\sigma_Y+\theta_3\sigma_Z])$
    """)


@app.cell
def _(np, wr):
    wr.write_Rn(1, [np.pi, np.pi/2, np.pi/3])


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Definitions of S and T

    $S = diag[1, i] = diag[1, e^{i\frac{\pi}{2}}]$

    $T = \sqrt{S}= diag[1, e^{i\frac{\pi}{4}}]$
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Write  $S, S^\dagger, T, T^\dagger$ at position=2.

    > These operations show up in the English File as `P1PH` and in the
    Picture File as `@P`. That is because $P_1 = n =\ket{1}\bra{1} = diag(0, 1)$ and the operation
    `P1PH` (i.e. $P_1$ Phase) by a phase angle $\theta$ equals the diagonal matrix $diag(1, e^{i\theta})$
    """)


@app.cell
def _(wr):
    wr.write_S(2)
    wr.write_S(2, herm=True)
    wr.write_T(2)
    wr.write_T(2, herm=True)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Write $CNOT = sigx(target\_pos)^{n(control\_pos)}$ with control_pos=3 and target_pos=1
    """)


@app.cell
def _(wr):
    wr.write_cnot(3, 1)

    # old way of doing it, still works
    # control_pos = 3
    # target_pos = 1
    # trols = Controls.new_single_trol(num_qbits, control_pos, kind=True)
    # wr.write_controlled_one_qbit_gate(
    #     target_pos, trols, OneQubitGate.sigx)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    At any point in the circuit, you can use a PRINT statement. This will print
    on the console, immediately after you create
    an object of the class SEO_simulator, a description of the state vector at that point in the circuit.
    Various styles of description are pre-canned for your convenience, or
    you can write your own. See use_PRINT() method of SEO_simulator class.
    Let's use a PRINT statement now in the pre-canned style "ALL".
    """)


@app.cell
def _(wr):
    wr.write_PRINT("ALL")


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Swap qubits 1 and 3
    """)


@app.cell
def _(wr):
    wr.write_qbit_swap(1, 3)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Recall that
    $P_1 = n = \ket{1}\bra{1}=diag(0, 1)$ and a P1 phase (P1PH) by $\theta$ is $diag(1, e^{i\theta})$. Write a singly controlled P1PH with control=c=3, target=t=1 and rads = pi/3.
    This gate equals $e^{i*rads*n(t) n(c)}$.
    """)


@app.cell
def _(np, wr):
    wr.write_c_P1PH(3, 1, rads=np.pi/3)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    If rads=pi, c_P1PH equals  $(-1)^{n(t)n(c)} = \sigma_Z(t)^{n(c)}$,
    which is commonly called a controlled Z and denoted by Cz. Write a Cz with c=3 and t=1.
    """)


@app.cell
def _(wr):
    wr.write_c_P1PH(3, 1)  # rads=np.pi is default


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Write a controlled rotation at qubit 0 in the Y direction, with a True (@) control at qubit 1, and a False (0) control at qubits 2 and 3.
    """)


@app.cell
def _(Controls, OneQubitGate, np, num_qbits, wr):
    target_pos = 0
    rads = 30*np.pi/180
    ax = 2 # y axis
    trols = Controls(num_qbits, {1:True, 2:False, 3:False})
    wr.write_controlled_one_qbit_gate(
        target_pos, trols, OneQubitGate.rot_ax, [rads, ax])


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Close English and Picture files.
    """)


@app.cell
def _(wr):
    wr.close_files()


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Look in files

    * <a href="../io_folder/hello_world_test_4_eng.txt">../io_folder/hello_world_test_4_eng.txt</a>
    * <a href="../io_folder/hello_world_test_4_ZLpic.txt">../io_folder/hello_world_test_4_ZLpic.txt</a>

    to see the quantum circuit that was generated.
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Once the English and Picture files are generated, you can ask the writer object wr to print them for you on screen
    """)


@app.cell
def _(wr):
    wr.print_eng_file(jup=True)


@app.cell
def _(wr):
    wr.print_pic_file(jup=True)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    You can ask wr for the path to the English and Picture files
    """)


@app.cell
def _(wr):
    print(wr.get_eng_file_path())


@app.cell
def _(wr):
    print(wr.get_pic_file_path())


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    You can generate a log file with an inventory of the English file by creating
    an object of the SEO_reader class with the flag `write_log` set to True
    """)


@app.cell
def _(SEO_reader, file_prefix, num_qbits):
    rdr = SEO_reader(file_prefix, num_qbits, write_log=True)
    return (rdr,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    The following file was just created

    * <a href="../io_folder/hello_world_test_4_log.txt">../io_folder/hello_world_test_4_log.txt</a>
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Once the log file is generated, you can ask the reader object rdr to print it for you on screen
    """)


@app.cell
def _(rdr):
    rdr.print_log_file()


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    You can ask rdr for the path to the log file
    """)


@app.cell
def _(rdr):
    print(rdr.get_log_file_path())


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Occasionally, especially for debugging purposes, you might want to display the
    product of a SEO (sequence of elementary operations, sequence of gates) as a 2^num_qbits dimensional
    unitary matrix. This can be done with the class SEO_MatrixProduct. Simply
    creating an object of this class multiplies the SEO and stores the result
    in its attribute `self.prod_arr`. Next we print that array for our example
    """)


@app.cell
def _(SEO_MatrixProduct, file_prefix, np, num_qbits):
    mp = SEO_MatrixProduct(file_prefix, num_qbits)
    print('product array=')
    print(np.array_str(mp.prod_arr, 
                       precision=2, suppress_small=True))


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Specify initial state vector for simulation. This example corresponds to $\ket{0}\ket{0}\ket{1}\ket{1}$. In ZL convention, last ket corresponds to bit 0.
    """)


@app.cell
def _(StateVec):
    init_st_vec = StateVec.get_standard_basis_st_vec([0, 0, 1, 1], ZL=True)
    return (init_st_vec,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Open a simulator. This automatically
    calculates the final state vector for the quantum circuit in the English file subject to
    the initial state vector that you give as input to the SEO_simulator constructor.
    Note that the PRINT statement that we inserted into the English file, prints, as promised,
    immediately after creating the SEO_simulator object.
    """)


@app.cell
def _(SEO_simulator, file_prefix, init_st_vec, num_qbits):
    sim = SEO_simulator(file_prefix, num_qbits, init_st_vec)
    return (sim,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Ask sim to print a description of final state vector
    """)


@app.cell
def _(sim):
    sim.describe_st_vec_dict(print_st_vec=True, do_pp=True,
                omit_zero_amps=True, show_pp_probs=True)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    The object sim of SEO_simulator, holds, at this point, the final state vector
    for the evolution of the circuit subject to the initial state vector chosen.
    You might want to sample the probability distribution defined
    by that final state vector, and obtain counts of each observed multi-qubit state
    for a given number of shots. This is the type
    of output that a real qc device gives, albeit
    our counts have no extrinsic noise. One can ask sim to simulate such counts as follows:
    """)


@app.cell
def _(sim):
    counts = sim.get_counts(num_shots=100)
    print(counts)
    return (counts,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    And you can ask the Plotter class to plot those counts as follows:
    """)


@app.cell
def _(Plotter, counts):
    Plotter.plot_counts(counts)


if __name__ == "__main__":
    app.run()
