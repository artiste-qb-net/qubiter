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
    # Examples of usage of Gate Angle Placeholder

    The word "Placeholder" is used in Qubiter (we are in good company, Tensorflow uses this word in the same way) to mean a variable for which we delay/postpone assigning a numerical value (evaluating it) until a later time. In the case of Qubiter, it is useful to define gates with placeholders standing for angles. One can postpone evaluating those placeholders until one is ready to call the circuit simulator, and then pass the values of the placeholders as an argument to the simulator’s constructor. Placeholders of this type can be useful, for example, with quantum neural nets (QNNs). In some QNN algorithms, the circuit gate structure is fixed but the angles of the gates are varied many times, gradually, trying to lower a cost function each time.

    > In Qubiter, legal variable names must be of form `#3` or `-#3` or `#3*.5` or
    `-#3*.5` where 3 can be replaced by any non-negative int, and .5 can
    be replaced by anything that can be an argument of float() without
    throwing an exception. In this example, the 3 that follows the hash
    character is called the variable number

    >NEW! (functional placeholder variables)
    Now legal variable names can ALSO be of the form `my_fun#1#2` or
    `-my_fun#1#2`, where
    * the 1 and 2 can be replaced by any non-negative integers and there
    might be any number > 0 of hash variables. Thus, there need not
    always be precisely 2 hash variables as in the example.
    * `my_fun` can be replaced by the name of any function with one or
    more input floats (2 inputs in the example), as long as the first
    character of the function's name is a lower case letter.

    >The strings `my_fun#1#2` or `-my_fun#1#2` indicate than one wants to
    use for the angle being replaced, the values of `my_fun(#1, #2)` or
    `-my_fun(#1, #2)`, respectively, where the inputs #1 and #2 are
    floats standing for radians and the output is also a float standing
    for radians.
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Requires the qubiter package to be installed (e.g. `pip install -e .`
    from the repo root, ideally inside a venv — see PORTING_NOTES.md).
    """)


@app.cell
def _():
    import numpy as np
    from qubiter.CktEmbedder import CktEmbedder
    from qubiter.EchoingSEO_reader import EchoingSEO_reader
    from qubiter.PlaceholderManager import PlaceholderManager
    from qubiter.SEO_reader import SEO_reader
    from qubiter.SEO_simulator import SEO_simulator
    from qubiter.SEO_writer import SEO_writer
    from qubiter.StateVec import StateVec

    return (
        CktEmbedder,
        EchoingSEO_reader,
        PlaceholderManager,
        SEO_reader,
        SEO_simulator,
        SEO_writer,
        StateVec,
        np,
    )


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    We begin by writing a simple circuit with 4 qubits. As usual, the following code will
    write an English and a Picture file in the `io_folder` directory. Note that some
    angles have been entered into the write() Python functions as legal
    variable names instead of floats. In the English file, you will see those legal
    names where the numerical values of those angles would have been.
    """)


@app.cell
def _(CktEmbedder, SEO_writer, np):
    num_qbits = 4
    file_prefix = 'placeholder_test'
    emb = CktEmbedder(num_qbits, num_qbits)
    wr = SEO_writer(file_prefix, emb)
    wr.write_Rx(2, rads=np.pi/7)
    wr.write_Rx(1, rads='#2*.5')
    wr.write_Rx(1, rads='my_fun1#2')
    wr.write_Rn(3, rads_list=['#1', '-#1*3', '#3'])
    wr.write_Rx(1, rads='-my_fun2#2#1')
    wr.write_cnot(2, 3)
    wr.close_files()
    return emb, file_prefix, num_qbits


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    The following 2 files were just written:
    1. <a href='../io_folder/placeholder_test_4_eng.txt'>../io_folder/placeholder_test_4_eng.txt</a>
    2. <a href='../io_folder/placeholder_test_4_ZLpic.txt'>../io_folder/placeholder_test_4_ZLpic.txt</a>
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Simply by creating an object of the class SEO_reader with the flag `write_log` set equal to True, you can create a log file which contains

    * a list of distinct variable numbers
    * a list of distinct function names

    encountered in the English file
    """)


@app.cell
def _(SEO_reader, file_prefix, num_qbits):
    rdr = SEO_reader(file_prefix, num_qbits, write_log=True)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    The following log file was just written:

    <a href='../io_folder/placeholder_test_4_log.txt'>../io_folder/placeholder_test_4_log.txt</a>
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Next, let us create two functions that will be used for the functional placeholders
    """)


@app.cell
def _():
    def my_fun1(x):
        return x*.5

    def my_fun2(x, y):
        return x + y

    return my_fun1, my_fun2


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    **Partial Substitution**

    This creates new files

    with `#1=30`, `#2=60`, `'my_fun1'->my_fun1`,

    but `#3`  and `'my_fun2'` still undecided
    """)


@app.cell
def _(
    EchoingSEO_reader,
    PlaceholderManager,
    SEO_writer,
    emb,
    file_prefix,
    my_fun1,
    np,
    num_qbits,
):
    vman = PlaceholderManager(eval_all_vars=False, var_num_to_rads={1: np.pi / 6, 2: np.pi / 3}, fun_name_to_fun={'my_fun1': my_fun1})
    wr_1 = SEO_writer(file_prefix + '_eval01', emb)
    EchoingSEO_reader(file_prefix, num_qbits, wr_1, vars_manager=vman)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    The following 2 files were just written:
    1. <a href='../io_folder/placeholder_test_eval01_4_eng.txt'>../io_folder/placeholder_test_eval01_4_eng.txt</a>
    2. <a href='../io_folder/placeholder_test_eval01_4_ZLpic.txt'>../io_folder/placeholder_test_eval01_4_ZLpic.txt</a>
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    The following code runs the simulator after substituting

    `#1=30`, `#2=60`, `#3=90`, `'my_fun1'->my_fun1`, `'my_fun2'->my_fun2`
    """)


@app.cell
def _(
    PlaceholderManager,
    SEO_simulator,
    StateVec,
    file_prefix,
    my_fun1,
    my_fun2,
    np,
    num_qbits,
):
    vman_1 = PlaceholderManager(var_num_to_rads={1: np.pi / 6, 2: np.pi / 3, 3: np.pi / 2}, fun_name_to_fun={'my_fun1': my_fun1, 'my_fun2': my_fun2})
    sim = SEO_simulator(file_prefix, num_qbits, verbose=False, vars_manager=vman_1)
    StateVec.describe_st_vec_dict(sim.cur_st_vec_dict)


if __name__ == "__main__":
    app.run()
