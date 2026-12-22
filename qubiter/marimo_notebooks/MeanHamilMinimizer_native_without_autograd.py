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
    # MeanHamilMinimizer, native without Autograd

    This notebook is a counterpart to the notebook `MeanHamilMinimizer_native_with_autograd`.
    The first problem in both notebooks is identical and done all natively, but here it is done with scipy instead of autograd.

    * Feedback loop between Qubiter and Qubiter
    * minimization via scipy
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

    return CktEmbedder, MeanHamilMinimizer, MeanHamil_native, QubitOperator, SEO_writer, np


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
                all_var_nums, fun_name_to_fun, simulator_name='SEO_simulator', num_samples=num_samples)
    targ_mhamil = MeanHamil_native(file_prefix, num_qbits, hamil,
                all_var_nums, fun_name_to_fun, simulator_name='SEO_simulator') # zero samples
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
    mini.find_min(minlib='scipy', method='Powell')


if __name__ == "__main__":
    app.run()
