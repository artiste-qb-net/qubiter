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
    # MeanHamilMinimizer, native with Tensorflow

       * Feedback loop between Qubiter and Qubiter
       * minimization via tensorflow
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## First Example (taken from Pennylane docs).
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Requires the qubiter package to be installed (e.g. `pip install -e .`
    from the repo root, ideally inside a venv — see PORTING_NOTES.md).
    """)


@app.cell
def _():
    from qubiter.adv_applications.MeanHamil_native import MeanHamil_native
    from qubiter.adv_applications.MeanHamilMinimizer import MeanHamilMinimizer
    from qubiter.CktEmbedder import CktEmbedder
    from qubiter.SEO_writer import SEO_writer
    from openfermion.ops import QubitOperator
    import numpy as np
    import tensorflow as tf
    # tf.enable_eager_execution()

    return CktEmbedder, MeanHamilMinimizer, MeanHamil_native, QubitOperator, SEO_writer, np, tf


@app.cell
def _(CktEmbedder, SEO_writer):
    num_qbits = 2
    file_prefix = 'mean_hamil_rigetti_test1'
    emb = CktEmbedder(num_qbits, num_qbits)
    wr = SEO_writer(file_prefix, emb)
    wr.write_Rx(0, rads='#1')
    wr.write_Ry(0, rads='-#2*.5')
    wr.close_files()
    return file_prefix, num_qbits, wr


@app.cell
def _(wr):
    wr.print_eng_file(jup=True)


@app.cell
def _(wr):
    wr.print_pic_file(jup=True)


@app.cell
def _():
    fun_name_to_fun = None
    return (fun_name_to_fun,)


@app.cell
def _(QubitOperator):
    hamil = QubitOperator('Z0', 1.)
    print('hamil=\n', hamil)
    return (hamil,)


@app.cell
def _():
    init_var_num_to_rads = {1: .3, 2: .8}
    all_var_nums = [1, 2]
    return all_var_nums, init_var_num_to_rads


@app.cell
def _(np):
    num_samples = 0
    print_hiatus = 4
    verbose = False
    np.random.seed(1234)
    return num_samples, print_hiatus, verbose


@app.cell
def _(
    MeanHamil_native,
    all_var_nums,
    file_prefix,
    fun_name_to_fun,
    hamil,
    num_qbits,
    num_samples,
):
    emp_mhamil = MeanHamil_native(file_prefix, num_qbits, hamil,
                all_var_nums, fun_name_to_fun, simulator_name='SEO_simulator_tf', num_samples=num_samples)
    targ_mhamil = MeanHamil_native(file_prefix, num_qbits, hamil,
                all_var_nums, fun_name_to_fun, simulator_name='SEO_simulator_tf') # zero samples
    return emp_mhamil, targ_mhamil


@app.cell
def _(
    MeanHamilMinimizer,
    all_var_nums,
    emp_mhamil,
    init_var_num_to_rads,
    print_hiatus,
    targ_mhamil,
    verbose,
):
    mini = MeanHamilMinimizer(emp_mhamil, targ_mhamil,
                     all_var_nums, init_var_num_to_rads,
                     print_hiatus=print_hiatus, verbose=verbose)
    return (mini,)


@app.cell
def _(mini):
    mini.find_min(minlib='tflow', num_iter=40, descent_rate=.1)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Second, more complicated example
    """)


@app.cell
def _(CktEmbedder, SEO_writer, np):
    num_qbits_1 = 4
    file_prefix_1 = 'mean_hamil_rigetti_test2'
    emb_1 = CktEmbedder(num_qbits_1, num_qbits_1)
    wr_1 = SEO_writer(file_prefix_1, emb_1)
    wr_1.write_Ry(2, rads=np.pi / 7)
    wr_1.write_Ry(1, rads='#2')
    wr_1.write_Rx(1, rads='#1')
    wr_1.write_cnot(2, 3)
    wr_1.write_qbit_swap(1, 2)
    wr_1.close_files()
    return file_prefix_1, num_qbits_1, wr_1


@app.cell
def _(wr_1):
    wr_1.print_eng_file(jup=True)


@app.cell
def _(wr_1):
    wr_1.print_pic_file(jup=True)


@app.cell
def _():
    fun_name_to_fun_1 = None
    return (fun_name_to_fun_1,)


@app.cell
def _(QubitOperator):
    hamil_1 = QubitOperator('X1 Y3 X1 Y1 X2', 0.4) + QubitOperator('Y2 X1', 0.7)
    print('hamil=\n', hamil_1)
    return (hamil_1,)


@app.cell
def _():
    init_var_num_to_rads_1 = {1: 2.1, 2: 1.2}
    all_var_nums_1 = [1, 2]
    return all_var_nums_1, init_var_num_to_rads_1


@app.cell
def _(np):
    num_samples_1 = 0
    print_hiatus_1 = 2
    verbose_1 = False
    np.random.seed(1234)
    return num_samples_1, print_hiatus_1, verbose_1


@app.cell
def _(
    MeanHamil_native,
    all_var_nums_1,
    file_prefix_1,
    fun_name_to_fun_1,
    hamil_1,
    num_qbits_1,
    num_samples_1,
):
    emp_mhamil_1 = MeanHamil_native(file_prefix_1, num_qbits_1, hamil_1, all_var_nums_1, fun_name_to_fun_1, simulator_name='SEO_simulator_tf', num_samples=num_samples_1)
    targ_mhamil_1 = MeanHamil_native(file_prefix_1, num_qbits_1, hamil_1, all_var_nums_1, fun_name_to_fun_1, simulator_name='SEO_simulator_tf')  # zero samples
    return emp_mhamil_1, targ_mhamil_1


@app.cell
def _(
    MeanHamilMinimizer,
    all_var_nums_1,
    emp_mhamil_1,
    init_var_num_to_rads_1,
    print_hiatus_1,
    targ_mhamil_1,
    verbose_1,
):
    mini_1 = MeanHamilMinimizer(emp_mhamil_1, targ_mhamil_1, all_var_nums_1, init_var_num_to_rads_1, print_hiatus=print_hiatus_1, verbose=verbose_1)
    return (mini_1,)


@app.cell
def _(mini_1):
    mini_1.find_min(minlib='tflow', num_iter=20, descent_rate=0.1)


if __name__ == "__main__":
    app.run()
