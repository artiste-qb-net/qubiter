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
    # Quantum Phase Estimation Examples

    This notebook gives some examples of how to use Qubiter to write and simulate a quantum
    circuit that does quantum phase estimation (qPE).

    Even though qPE was invented by Kitaev, it can be understood
    (See IBM Quantum Experience Tutorial for the details) as
    a quantum computer version of a much earlier model, namely,
    the von Neumann Pointer-System model for a quantum
    mechanical measurement.

    In the case of quantum computers,
    the Pointer in von Neumann's model is represented by several "pointer qubits"
    and the System by several "system qubits".
    The matrix U whose eigenvalues we wish to find
    acts on the System qubits.

    In Qubiter, we call the "pointer qubits" the "probes", and the qbits that U acts on the "atom qbits". We call U the "atom matrix".
    $\newcommand{\bra}[1]{\left\langle{#1}\right|}$
    $\newcommand{\ket}[1]{\left|{#1}\right\rangle}$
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
    from qubiter.adv_applications.PhaseEstSEO_writer import PhaseEstSEO_writer
    from qubiter.adv_applications.PhaseEstSEO_writer import AtomWriter
    import numpy as np

    return (
        AtomWriter,
        CktEmbedder,
        Controls,
        OneQubitGate,
        PhaseEstSEO_writer,
        SEO_simulator,
        SEO_writer,
        StateVec,
        np,
    )


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Example a:
    In this example, 2 qbits are used

    probe qubits = {0},

    atom qubits = {1}

    The atom matrix is the X Pauli matrix, $U = \sigma_X$

    Eigenvectors of U are

    $H\ket{0} = \frac{1}{\sqrt{2}}(\ket{0} + \ket{1})$ for +1

    $H\ket{1} = \frac{1}{\sqrt{2}}(\ket{0} - \ket{1})$ for -1

    where $H = \frac{1}{\sqrt{2}}\left[ \begin{array}{cc} 1 & 1\\ 1 & -1 \end{array}\right ]$
    is the Hadamard matrix
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Open a writer, tell it where to write to.
    We will use zero bit last (ZL) convention.
    """)


@app.cell
def _(CktEmbedder, SEO_writer):
    num_qbits = 2
    emb = CktEmbedder(num_qbits, num_qbits)
    file_prefix = 'ph_est_nb_a'
    wr = SEO_writer(file_prefix, emb)
    return file_prefix, num_qbits, wr


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Next write the whole circuit
    """)


@app.cell
def _(Controls, OneQubitGate, num_qbits, wr):
    wr.write_one_qbit_gate(1, OneQubitGate.had2)
    wr.write_one_qbit_gate(0, OneQubitGate.had2)

    control_pos = 0
    target_pos = 1
    trols = Controls.new_single_trol(num_qbits, control_pos, kind=True)
    wr.write_controlled_one_qbit_gate(
        target_pos, trols, OneQubitGate.sigx)

    wr.write_one_qbit_gate(0, OneQubitGate.had2)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Close English and Picture files
    """)


@app.cell
def _(wr):
    wr.close_files()


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Look in files

    * <a href="../io_folder/ph_est_nb_a_2_eng.txt">../io_folder/ph_est_nb_a_2_eng.txt</a>
    * <a href="../io_folder/ph_est_nb_a_2_ZLpic.txt">../io_folder/ph_est_nb_a_2_ZLpic.txt</a>

    to see the quantum circuit that was generated
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Print the Picture file
    """)


@app.cell
def _(wr):
    wr.print_pic_file(jup=True)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Specify initial state vector for simulation.
    """)


@app.cell
def _(StateVec):
    init_st_vec = StateVec.get_standard_basis_st_vec([0, 0])
    return (init_st_vec,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Open a simulator. This automatically
    multiplies quantum circuit in given file.
    """)


@app.cell
def _(SEO_simulator, file_prefix, init_st_vec, num_qbits):
    sim = SEO_simulator(file_prefix, num_qbits, init_st_vec)
    return (sim,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Print description of final state vector
    """)


@app.cell
def _(StateVec, sim):
    StateVec.describe_st_vec_dict(sim.cur_st_vec_dict, 
            print_st_vec=True, do_pp=True, omit_zero_amps=True, show_pp_probs=True)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Example b:
    In this example, num_qbits are used

    probe qubits = {0, 1, 2, ..., num_qbits-2}

    atom qubits = {num_qbits-1}

    The atom matrix is a Z axis rotation, $U = e^{i*rads*\sigma_Z}$, for some
    Real number $rads$

    Eigenvectors of U are same as those for $\sigma_Z$, $\ket{0}$ and $\ket{1}$
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    An object of the AtomWriter2 class will be called by the writer of the full qPE circuit
    to write the powers of the atom matrix.
    """)


@app.cell
def _(AtomWriter, OneQubitGate):
    class AtomWriter2(AtomWriter):
    
        def __init__(self, do_write, rads, **kwargs):
            self.rads = rads
            AtomWriter.__init__(self, do_write, **kwargs)
        
        def write_pow(self, power):
            z_axis = 3
            self.write_one_qbit_gate(0, OneQubitGate.rot_ax, [power*self.rads, z_axis])
        
        def write_pow_hermitian(self, power):
            z_axis = 3
            self.write_one_qbit_gate(0, OneQubitGate.rot_ax, [-power*self.rads, z_axis])

    return (AtomWriter2,)


@app.cell
def _(
    AtomWriter2,
    CktEmbedder,
    PhaseEstSEO_writer,
    SEO_simulator,
    StateVec,
    np,
):
    for num_qbits_1 in range(2, 9):
        print('-----------------Number of bits=', num_qbits_1)
        rads = 2 * np.pi / 16
        atom_wr = AtomWriter2(rads=rads, do_write=False)
        file_prefix_1 = 'ph_est_nb_b'
        emb_1 = CktEmbedder(num_qbits_1, num_qbits_1)
        wr_1 = PhaseEstSEO_writer(do_write=True, num_probe_bits=num_qbits_1 - 1, atom_writer=atom_wr, file_prefix=file_prefix_1, emb=emb_1)
        wr_1.close_files()
        wr_1.print_pic_file(jup=True)
        init_st_vec_1 = StateVec.get_standard_basis_st_vec([0] * num_qbits_1)
        sim_1 = SEO_simulator(file_prefix_1, num_qbits_1, init_st_vec_1)
        StateVec.describe_st_vec_dict(sim_1.cur_st_vec_dict, print_st_vec=True, do_pp=True, omit_zero_amps=True, show_pp_probs=True)
        print('spike_bit prediction=', num_qbits_1 - 1 + np.log2(rads / (2 * np.pi)))


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    We have printed the result for a range of $num\_bits$. The very
    last line for each $num\_bits$ printed tells the bit where we predict the spike (P(1)>>P(0)) will occur.
    If

    $rads = \frac{2 \pi}{2^r}$,

    then we predict that

    $spike\_bit + r = num\_bits -1 = num\_probes$

    If $rads$ cannot be expressed in this form, then the distributions over
    the first $num\_bits - 1$ bits will have multiple spikes at a bit $spike\_bit$ such that

    $rads \approx 2\pi \sum_{spike\_bit} \frac{2^{spike\_bit}}{2^{num\_probes}}= 2\pi \sum_{k=0}^{num\_probes - 1} \frac{2^k}{2^{num\_probes}}n(k)$

    for $0 \leq rads \leq 2\pi$, where $n(k)=1$ if $k$ is a spike bit
    and $n(k)=0$ otherwise.
    """)


if __name__ == "__main__":
    app.run()
