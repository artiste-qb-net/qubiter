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
    ##  Teleportation example showcasing IF_M blocks
    This notebook uses Qubiter to illustrate quantum Teleportation
    of the pure state of one qubit (at 0) to another qubit (at 2) with the help of an ancilla qubit (at 1).

    The purpose of this notebook is not to teach about the "theory" behind quantum Teleportation.
    For that, the reader can go to numerous sources on the internet (Wikipedia, course notes, etc.)
    The purpose is to showcase some of the features of Qubiter, especially IF_M blocks (and also PRINT statements and calculations and plotting of various density matrices associated with any quantum circuit).

    For a full inventory of Qubiter English file commands, see <a href="../qubiter_rosetta_stone.pdf">
    Qubiter's Rosetta Stone pdf</a>

    IBM has posted at https://github.com/QISKit/qiskit-tutorial, a jupyter notebook similar to this one, analysing the same quantum circuit for quantum Teleportation from one qubit to another. Their notebook uses IBM's qasm language instead of Qubiter's language so you might profit from comparing their notebook to this one to decide which qc language you prefer. Qubiter includes subroutines that can translate its language to IBM qasm that can then be run on IBM qc hardware.
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Requires the qubiter package to be installed (e.g. `pip install -e .`
    from the repo root, ideally inside a venv — see PORTING_NOTES.md).
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Next do imports:
    """)


@app.cell
def _():
    from qubiter.SEO_writer import SEO_writer
    from qubiter.SEO_simulator import SEO_simulator
    from qubiter.StateVec import StateVec
    from qubiter.Plotter import Plotter
    from qubiter.CktEmbedder import CktEmbedder
    from qubiter.Controls import Controls
    import numpy as np
    import matplotlib.pyplot as plt
    import seaborn as sea; sea.set()

    return CktEmbedder, Controls, Plotter, SEO_simulator, SEO_writer, StateVec, np, plt, sea


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Number of qubits is 3.
    Note that we use "bit" for both qbits and cbits.
    Use a trivial circuit embedder that embeds 3 qubits into same 3 qubits
    """)


@app.cell
def _(CktEmbedder):
    num_qbits = 3
    emb = CktEmbedder(num_qbits, num_qbits)
    return emb, num_qbits


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Open a writer, and tell it where to write to.
    We will use zero bit last (ZL) convention which is the default.
    """)


@app.cell
def _(SEO_writer, emb):
    file_prefix = 'teleportation-with-ifs'
    wr = SEO_writer(file_prefix, emb)
    return file_prefix, wr


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Write English and Picture files of the quantum circuit. Close those files once finished writing to them.
    """)


@app.cell
def _(Controls, np, num_qbits, wr):
    wr.write_Rn(0, list(np.pi/180*np.array([20, 68, 46])))
    wr.write_PRINT("ALL")

    wr.write_H(1)
    wr.write_cnot(control_bit=1, target_bit=2)
    #wr.write_one_qbit_gate(0, OneQubitGate.rot_ax, [-np.pi/8, 2])
    wr.write_cnot(control_bit=0, target_bit=1)
    wr.write_H(0)
    wr.write_PRINT("ALL")

    wr.write_MEAS(0, kind=2)
    wr.write_MEAS(1, kind=2)

    wr.write_PRINT("ALL")
    wr.write_IF_M_beg(Controls.new_single_trol(num_qbits, 0, True))
    wr.write_Z(2)
    wr.write_IF_M_end()
    wr.write_PRINT("ALL")
    wr.write_IF_M_beg(Controls.new_single_trol(num_qbits, 1, True))
    wr.write_X(2)
    wr.write_IF_M_end()
    wr.write_PRINT("ALL")
    
    wr.close_files()


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    The English and Picture files just produced have been stored in the io_folder. Here are links to them:
    * <a href="../io_folder/teleportation-with-ifs_3_eng.txt">../io_folder/teleportation-with-ifs_3_eng.txt</a>
    * <a href="../io_folder/teleportation-with-ifs_3_ZLpic.txt">../io_folder/teleportation-with-ifs_3_ZLpic.txt</a>
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Let's print the English file:
    """)


@app.cell
def _(wr):
    wr.print_eng_file(jup=True)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Let's print the Picture file.

    Time points downward, and, since we are using the ZL convention, the 0th qubit is rightmost.

    Note that after an M measurement, vertical lines "|"
    directly under M are replaced by colons ":"

    Line n of English file corresponds to line n of Picture file.
    """)


@app.cell
def _(wr):
    wr.print_pic_file(jup=True)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Now we create a simulator object with the ground state (|0> for each qubit) as initial state.
    Creating the simulator automatically evolves the state from initial to final.

    The PRINT statements that we have inserted in the quantum circuit print to
    screen the state of the circuit at the line where they appear in the English and Picture files.
    Each PRINT is identified by its line number (line numbers start with 1, what is called 1 based numbers) in the Eng and Pic files.
    """)


@app.cell
def _(SEO_simulator, StateVec, file_prefix, num_qbits):
    init_st_vec = StateVec.get_ground_st_vec(num_qbits)
    sim = SEO_simulator(file_prefix, num_qbits, init_st_vec)
    return (sim,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Initially, all qubits are in state |0>. Line 1 of the circuit rotates qubit 0 by an arbitrary one qubit rotation.
    Line 2 has a PRINT statement. If you look at the code for SEO_simulator.use_PRINT(),
    you will see that a PRINT statement in format "ALL" prints stuff to screen and also stores
    at sim.cached_sts[line_num] a copy of the current state.

    Next we convert the cached state at line_num=2 to
    a density matrix called den_mat1. Then we convert den_mat1 to a Pandas dataframe
    and display that dataframe as an HTML table. States are labeled in binary ZL (Zero bit last) convention.
    """)


@app.cell
def _(Plotter, StateVec, num_qbits, sim):
    # density  matrix cached at line number 2 of eng & pic files
    den_mat1 = StateVec.get_den_mat(num_qbits, sim.cached_sts[2])
    den_mat1_df = Plotter.get_den_mat_df(num_qbits, den_mat1)
    # pan.set_option('precision', 5)
    # print("\nden_mat1=\n", den_mat1_df)
    den_mat1_df.style.format("{:.4}")


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Next we convert the final state (which is the current state of the simulator)
    to a density matrix called den_mat2. Then we convert that to a Pandas dataframe
    and display that dataframe as an HTML table.
    """)


@app.cell
def _(Plotter, StateVec, num_qbits, sim):
    den_mat2 = StateVec.get_den_mat(num_qbits, sim.cur_st_vec_dict)
    den_mat2_df = Plotter.get_den_mat_df(num_qbits, den_mat2)
    # print("\nden_mat2=\n", den_mat2_df)
    den_mat2_df.style.format("{:.3}")
    return den_mat2, den_mat2_df


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Next we plot the entries of the square matrix den_mat2 as phasor arrows in a square grid (what is called a quiver plot).
    """)


@app.cell
def _(Plotter, den_mat2_df):
    Plotter.plot_phasors(['den_mat2'], den_mat_df_list=[den_mat2_df])


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Next we create a dataframe df by replacing each entry of den_mat2's dataframe by
    its magnitude. Then we display df as an HTML table.
    """)


@app.cell
def _(den_mat2_df, np):
    df = den_mat2_df.apply(lambda x : np.sqrt((x*np.conj(x)).to_numpy().real))
    df
    return (df,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    df is a square dataframe of non-negative numbers so it begs to be plotted as a so called heatmap, using the wonderful package called seaborn.
    """)


@app.cell
def _(df, plt, sea):
    plt.close('all')
    ax = sea.heatmap(df, cmap="YlGnBu")
    ax.set_title('den_mat2  magnitude')
    plt.yticks(rotation=0) 
    plt.xticks(rotation=90)
    plt.show()


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    The impurity of a density matrix $\rho$ is defined as $abs({\rm tr}(\rho^2) - 1 )$. It equals zero iff $\rho$
    is a pure state. Note that den_mat2 is not a pure state.
    """)


@app.cell
def _(StateVec, den_mat2):
    print("impurity of den_mat2=", StateVec.get_impurity(den_mat2))


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Next we calculate the trace over bits 0 and 1 of den_mat2. We call this partial
    density matrix tr01_den_mat2. We convert it to a dataframe, and display that dataframe as an HTML table.
    Note that the state at qubit 0 in den_mat1 has been successfully duplicated at qubit 2
    with density matrix tr01_den_mat2.
    """)


@app.cell
def _(Plotter, StateVec, den_mat2, num_qbits):
    tr01_den_mat2 = StateVec.get_partial_tr(num_qbits, den_mat2, {0, 1})
    tr01_den_mat2_df = Plotter.get_den_mat_df(1, tr01_den_mat2)
    # print("\ntr01_den_mat2=\n", tr01_den_mat2_df)
    tr01_den_mat2_df.style.format("{:.4}")
    return (tr01_den_mat2,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    As expected, tr01_den_mat2 is a pure state.
    """)


@app.cell
def _(StateVec, tr01_den_mat2):
    print("impurity of tr01_den_mat2=", StateVec.get_impurity(tr01_den_mat2))


if __name__ == "__main__":
    app.run()
