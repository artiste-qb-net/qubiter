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
    # Stairs Circuit and its gradients evaluated using native simulators

    A "quantum cost function" is the mean value of a
    Hermitian operator, wherein that mean value is calculated empirically from
    the data yielded by a physical quantum computer. (In this notebook, however, we fake that data
    with a Qubiter simulator. Just warming up. Brrmm! Brrmm! Everything is setup
    so that calls to a real physical qc such as Rigetti's qc can be easily substituted for the
    calls to the Qubiter simulator)

    A Stairs circuit is a quantum circuit that in its full generality can
    parametrize a completely general quantum state vector.

    In this notebook, we consider a special quantum cost function in which
    a Stairs circuit provides the state vector with which the mean values are calculated.
    I like to say that the Stairs circuit is the kernel of the quantum cost function. Our ultimate intention is to
    minimize this cost function using gradient descent. But to do that, we must first calculate
    the derivatives (gradients) of the cost function. That is what we will do in this notebook: calculate all the derivatives of a quantum cost function whose kernel is a Stairs circuit.

     In particular,
    this notebook runs through their paces 4 Qubiter classes that increasingly build on each other

    *  `StairsCkt_writer`, writes English and Picture files for a Stairs quantum circuit
    *  `StairsDeriv_writer`, writes English and Picture files for several quantum circuits that are needed to evaluate the derivatives of a Stairs circuit
    *  `StairsDeriv_native`, evaluates the 4 derivatives of a single gate of a Stairs circuit. It uses native Qubiter simulators to do this. Qubiter also has an analogous class `StairsDeriv_rigetti` that uses Rigetti simulators or their real physical qc. We will demo that class in a future notebook.
    *  `StairsAllDeriv_native`, evaluates all the derivatives, for all the gates of a Stairs circuit. It uses native Qubiter simulators to do this. Qubiter also has an analogous class `StairsAllDeriv_rigetti` that uses Rigetti simulators or their real physical qc.  We will demo that class in a future notebook.

    For an explanation of the theory behind the software that is being demo-ed in this notebook, see the following
    pdf included with the Qubiter distribution.

    >Title:
    Calculation of the Gradient of a Quantum Cost Function using "Threading".
    Application of these "threaded gradients" to a
    Quantum Neural Net
    inspired by
    Quantum Bayesian Networks,

    > https://github.com/artiste-qb-net/qubiter/blob/master/adv_applications/threaded_grad.pdf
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
    # class StairsCkt_writer
    """)


@app.cell
def _():
    from qubiter.adv_applications.StairsCkt_writer import StairsCkt_writer
    from qubiter.CktEmbedder import CktEmbedder
    import numpy as np
    import pprint as pp

    return CktEmbedder, StairsCkt_writer, np, pp


@app.cell
def _(StairsCkt_writer):
    # print docstring of the class
    print(StairsCkt_writer.__doc__)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Before using class `StairsCkt_writer` to write a quantum circuit,
    we introduce some static methods belonging to this class
    that are very helpful, not just with
    this class, but with all the other classes related to the stairs circuit.

    `get_gate_str_to_rads_list()` returns a dictionary that maps a gate string to
    a list of 4 radians. The gate string is the unique name we will give to each gate of
    the Stairs circuit, and the 4 radians are the values of the angles
    characterizing a general U(2) transformation, $(t_0, t_1, t_2, t_3)$
    in $e^{i(t_0, + t_1\sigma_X + t_2\sigma_Y+ t_3\sigma_Z)}$,
    where $\sigma_X, \sigma_Y, \sigma_Z$ are the Pauli matrices.
    The user can select among 3 fill types, either 'const' for a constant value,
    'rand' for random values, or '#int' for a hash followed by a unique int.
    """)


@app.cell
def _(StairsCkt_writer, pp):
    num_qbits = 3
    for fill_type in ['const', 'rand', '#int']:
        di = StairsCkt_writer.get_gate_str_to_rads_list(
            num_qbits, fill_type, rads_const=.3)
        pp.pprint(di)
    return (num_qbits,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Above, we asked `get_gate_str_to_rads_list()`
    to print a dictionary  for a fully connected Quantum Bayesian network,
    one in which every gate has all qubits to the left of its U as parents. It is
    also possible to ask `get_gate_str_to_rads_list()`
    to print a dictionary for a non-fully connected QB net,
    wherein only some, not all, of the qubits to the left of the U are parents.
    This can be done by specifying a value for

    `u2_bit_to_higher_bits`

    For a 3 qubit case, if one sets that variable to

    `{0: [1, 2], 1: [2], 2: []}`

    or to None, one gets a fully connected QB net.
    This is what happens if one sets it to

    `{0: [2], 1: [2], 2: []}`

    instead:
    """)


@app.cell
def _(StairsCkt_writer, num_qbits, pp):
    u2_bit_to_higher_bits = {0: [2], 1: [2], 2: []}
    di_1 = StairsCkt_writer.get_gate_str_to_rads_list(num_qbits, '#int', u2_bit_to_higher_bits=u2_bit_to_higher_bits)
    pp.pprint(di_1)
    return (di_1,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Another helpful static method of the class `StairsCkt_writer`  is `get_var_num_to_rads()`.
    If the input `di` equals a `gate_str_to_rads_list` dictionary,
    then this method extracts all the ints to the right of a hash
    and maps them to a float. The float can be either a constant (fill_type='const')
    or a random number (fill_type='rand')
    """)


@app.cell
def _(StairsCkt_writer, di_1, pp):
    vn_to_r = StairsCkt_writer.get_var_num_to_rads(di_1, fill_type='const', rads_const=0.3)
    pp.pprint(vn_to_r)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Another helpful static method of the class `StairsCkt_writer`  is `make_array_from_gate_str_to_rads_list()`.
    If the input `di` equals a `gate_str_to_rads_list` dictionary,
    then this method converts that dictionary into a numpy array. (It works even for strings!)
    """)


@app.cell
def _(StairsCkt_writer, di_1):
    arr = StairsCkt_writer.make_array_from_gate_str_to_rads_list(di_1)
    print('arr=\n', arr)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    After much ado, we finally call the constructor of class  `StairsCkt_writer`.
    This writes English and Picture files in the `io_folder`.
    """)


@app.cell
def _(CktEmbedder, StairsCkt_writer):
    num_qbits_1 = 4
    gate_str_to_rads_list = StairsCkt_writer.get_gate_str_to_rads_list(num_qbits_1, '#int')
    file_prefix = 'stairs_writer_test'
    emb = CktEmbedder(num_qbits_1, num_qbits_1)
    wr = StairsCkt_writer(gate_str_to_rads_list, file_prefix, emb)
    wr.close_files()
    return (wr,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Next, we ask the writer `wr` to print the English and Picture files that it just created
    """)


@app.cell
def _(wr):
    wr.print_eng_file(jup=True)
    wr.print_pic_file(jup=True)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # class StairsDerivCkt_writer
    """)


@app.cell
def _():
    from qubiter.adv_applications.StairsDerivCkt_writer import StairsDerivCkt_writer

    return (StairsDerivCkt_writer,)


@app.cell
def _(StairsDerivCkt_writer):
    # print docstring of the class
    print(StairsDerivCkt_writer.__doc__)


@app.cell
def _(CktEmbedder, StairsCkt_writer, np):
    num_qbits_2 = 4
    parent_num_qbits = num_qbits_2 - 1  # one bit for ancilla
    gate_str_to_rads_list_1 = StairsCkt_writer.get_gate_str_to_rads_list(parent_num_qbits, 'const', rads_const=np.pi / 2)
    file_prefix_1 = 'stairs_deriv_writer_test'
    emb_1 = CktEmbedder(num_qbits_2, num_qbits_2)
    return emb_1, file_prefix_1, gate_str_to_rads_list_1


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    One of the inputs to the constructor of class `StairsDerivCkt_writer`
    is `deriv_gate_str`, which should be a well-formed gate string specifying
    what gate of the stairs circuit we want to differentiate.
    For that, we will use the second key of the `gate_str_to_rads_list` dictionary
    """)


@app.cell
def _(gate_str_to_rads_list_1):
    deriv_gate_str = list(gate_str_to_rads_list_1.keys())[2]
    print(deriv_gate_str)
    return (deriv_gate_str,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    We next call the constructor of class
    `StairsDerivCkt_writer` for two typical cases,
    and then print the English and Picutre files for each of the 2 cases
    """)


@app.cell
def _(
    StairsDerivCkt_writer,
    deriv_gate_str,
    emb_1,
    file_prefix_1,
    gate_str_to_rads_list_1,
):
    for deriv_direc, dpart_name, has_neg_polarity in [(0, 'single', None), (3, 's', True)]:
        wr_1 = StairsDerivCkt_writer(deriv_gate_str, has_neg_polarity, deriv_direc, dpart_name, gate_str_to_rads_list_1, file_prefix_1, emb_1)
        wr_1.close_files()
        print('%%%%%%%%%%%%%%%%%%%%%%%%%%')
        wr_1.print_eng_file(jup=True)
        wr_1.print_pic_file(jup=True)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # class StairsDeriv_native
    """)


@app.cell
def _():
    from qubiter.adv_applications.StairsDeriv_native import StairsDeriv_native
    from openfermion.ops import QubitOperator

    return QubitOperator, StairsDeriv_native


@app.cell
def _(StairsDeriv_native):
    # print docstring of the class
    print(StairsDeriv_native.__doc__)


@app.cell
def _(StairsCkt_writer, np, pp):
    num_qbits_3 = 4
    parent_num_qbits_1 = num_qbits_3 - 1  # one bit for ancilla
    u2_bit_to_higher_bits_1 = {0: [2], 1: [2], 2: []}
    # u2_bit_to_higher_bits = None
    gate_str_to_rads_list_2 = StairsCkt_writer.get_gate_str_to_rads_list(parent_num_qbits_1, '#int', rads_const=np.pi / 2, u2_bit_to_higher_bits=u2_bit_to_higher_bits_1)
    pp.pprint(gate_str_to_rads_list_2)
    return gate_str_to_rads_list_2, parent_num_qbits_1


@app.cell
def _(gate_str_to_rads_list_2):
    deriv_gate_str_1 = list(gate_str_to_rads_list_2.keys())[2]
    print(deriv_gate_str_1)
    return (deriv_gate_str_1,)


@app.cell
def _():
    file_prefix_2 = 'stairs_deriv_native_test'
    return (file_prefix_2,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    The Hamiltonian `hamil` is entered as an object of class `QubitOperator`
    of the open source library `OpenFermion`. The class
    constructor simplifies the input. Once simplified, `hamil` must be a
    linear combination with real coefficients of "pauli strings"
    """)


@app.cell
def _(QubitOperator):
    hamil = QubitOperator('X1 Y0 X1 Y1', .4) +\
        QubitOperator('Y2 X1', .7)
    print(hamil)
    return (hamil,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Creating an object `der` of `StairsCkt_writer` doesn't do the whole trick. You
    then need to call `der.get_mean_val(var_num_to_rads)` to get a list of the 4 partial derivatives wrt
    the 4 parameters of the U(2) transformation for the gate called `deriv_gate_str`
    """)


@app.cell
def _(
    StairsCkt_writer,
    StairsDeriv_native,
    deriv_gate_str_1,
    file_prefix_2,
    gate_str_to_rads_list_2,
    hamil,
    np,
    parent_num_qbits_1,
):
    der = StairsDeriv_native(deriv_gate_str_1, gate_str_to_rads_list_2, file_prefix_2, parent_num_qbits_1, hamil)
    var_num_to_rads = StairsCkt_writer.get_var_num_to_rads(gate_str_to_rads_list_2, 'const', rads_const=np.pi / 2)
    partials_list = der.get_mean_val(var_num_to_rads)
    print('partials_list=', partials_list)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # class StairsAllDeriv_native
    """)


@app.cell
def _():
    from qubiter.adv_applications.StairsAllDeriv_native import StairsAllDeriv_native

    return (StairsAllDeriv_native,)


@app.cell
def _(StairsAllDeriv_native):
    # print docstring of the class
    print(StairsAllDeriv_native.__doc__)


@app.cell
def _(QubitOperator, StairsAllDeriv_native, StairsCkt_writer, np, pp):
    num_qbits_4 = 4
    parent_num_qbits_2 = num_qbits_4 - 1  # one bit for ancilla
    u2_bit_to_higher_bits_2 = {0: [2], 1: [2], 2: []}
    # u2_bit_to_higher_bits = None
    gate_str_to_rads_list_3 = StairsCkt_writer.get_gate_str_to_rads_list(parent_num_qbits_2, '#int', rads_const=np.pi / 2, u2_bit_to_higher_bits=u2_bit_to_higher_bits_2)
    pp.pprint(gate_str_to_rads_list_3)
    file_prefix_3 = 'stairs_all_deriv_native_test'
    hamil_1 = QubitOperator('Y0 X1', 0.4) + QubitOperator('X0', 0.7)
    der_1 = StairsAllDeriv_native(gate_str_to_rads_list_3, file_prefix_3, parent_num_qbits_2, hamil_1)
    var_num_to_rads_1 = StairsCkt_writer.get_var_num_to_rads(gate_str_to_rads_list_3, 'const', rads_const=np.pi / 2)
    gate_str_to_partials_list = der_1.get_mean_val(var_num_to_rads_1)
    pp.pprint(gate_str_to_partials_list)


if __name__ == "__main__":
    app.run()
