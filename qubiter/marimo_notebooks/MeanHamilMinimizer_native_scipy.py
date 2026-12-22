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
    # MeanHamilMinimizer native scipy

    The purpose of this notebook is to describe a naive but pedagogical,
    first baby step, in the implementation
    of what is called in Qubiter the Mean Hamiltonian Minimization problem.

    The qc history of this problem started with quantum chemists planning to
    use on a qc the phase estimation algo invented by Kitaev? (an algo that
    is also implemented in Qubiter) to estimate the energy levels (
    eigenvalues) of simple molecules, initially H2. Then a bunch of people
    realized, heck, rather than trying to estimate the eigenvalues of a
    Hamiltonian by estimating the phase changes it causes, we can estimate
    those eigenvalues more efficiently by estimating the mean value of that
    Hamiltonian as measured empirically on a qc. Basically, just the
    Rayleigh-Ritz method, one of the oldest tricks in the book. One of the
    first papers to propose this mean idea is
    https://arxiv.org/abs/1304.3061 Their algo is commonly referred to by
    the ungainly name VQE (Variational Quantum Eigensolver) VQE was
    originally applied to do quantum chemistry with a qc. But now Rigetti
    and others have renamed it hybrid quantum-classical quantum computing
    and pointed out that it's an algo that has wide applicability, not just
    to quantum chemistry.

    The idea behind hybrid quantum-classical is very simple. One has a
    classical box CBox and a quantum box QBox. The gates of QBox depend on N
    gate parameters. QBox sends info to CBox. CBox sends back to QBox N new
    gate parameters that will lower some cost function. This feedback
    process between CBox and QBox continues until the cost is minimized. The
    cost function is the mean value of a Hamiltonian which is estimated
    empirically from data obtained from the qc which resides inside the QBox.

    To minimize a function of N continuous parameters, one can use some
    methods like simulated annealing and Powell that do not require
    calculating derivatives, or one can use methods that do use derivatives.
    Another possible separation is between methods that don't care which
    local minimum they find, as long as they find one of them, and those
    methods that try to find the best local minimum of them all, the so
    called global minimum. Yet another separation is between methods that
    allow constraints and those that don't.

    Among the methods that do use derivatives, the so called gradient based
    methods only use the 1st derivative, whereas other methods use both
    first (Jacobian) and second (Hessian) derivatives. The performance of
    those that use both 1st and 2nd derivatives degrades quickly as N grows.
    Besides, calculating 2nd derivatives is very expensive. Hence, methods
    that use the 2nd derivatives are practically useless in the neural
    network field where N is usually very large. In that field, gradient
    based methods rule.

    A method that uses no derivatives is Powell. A gradient based method
    that is designed to have a fast convergence rate is the Conjugate
    Gradient (CG) method. Another gradient based method is back-propagation
    (BP). BP can be implemented as distributed computing much more easily
    than other gradient based methods so it is favored by the most popular
    computer programs for doing distributed AI, such as PyTorch and
    Tensorflow.

    Qubiter can perform minimization using various minlibs (minimization
    software libraries) such as 'scipy', 'autograd', 'pytorch', 'tflow'. It
    can also use various devices (aka simulators or backends), either
    virtual or real, to do the minimization.

    Non-scipy minlibs implement backprop.

    The 'scipy' minlib is a wrapper for the scipy function
    `scipy.optimize.minimize`. This scipy umbrella method implements many
    minimization methods, including Powell and CG.

    https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.minimize.html

    By a native device, we mean one that uses Qubiter native simulators like
    SEO_simulator.

    So, without further ado, here is an example of the use of
    class `MeanHamilMinimizer` with a scipy minlib and native device.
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
    Requires the qubiter package to be installed (e.g. `pip install -e .`
    from the repo root, ideally inside a venv — see PORTING_NOTES.md).
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Next we construct a simple 4 qubit circuit that depends on two placeholder variables
    `#1` and `#2`. These are the continuous variables that we will vary
     to minimize a cost function. The cost function will be specified later.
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
def _(CktEmbedder, SEO_writer, np):
    num_qbits = 4
    file_prefix = 'mean_hamil_native_test'
    emb = CktEmbedder(num_qbits, num_qbits)
    wr = SEO_writer(file_prefix, emb)
    wr.write_Rx(2, rads=np.pi/7)
    wr.write_Rx(1, rads='#2*.5')
    wr.write_Rn(3, rads_list=['#1', '-#1*3', '#2'])
    wr.write_Rx(1, rads='-my_fun#2#1')
    wr.write_cnot(2, 3)
    wr.close_files()
    return file_prefix, num_qbits, wr


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    The code above wrote inside Qubiter's `io_folder`, two files,
    an English file and a Picture file. We next ask the writer object
    wr to print those two files for us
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
    The circuit depends on a placeholder function called `my_fun`.
    This function will remain fixed during the
    minimization process but it must be defined
    and it must be passed in inside an input dictionary to
    the constructor of class `MeanHamil`
    """)


@app.cell
def _():
    def my_fun(x, y):
        return x + .5*y

    fun_name_to_fun = {'my_fun': my_fun}
    return (fun_name_to_fun,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    One must also pass into the constructor of `MeanHamil`, the value of a Hamiltonian called `hamil`.
    Qubiter stores `hamil` in an object of the class `QubitOperator`
    from the open source Python library `OpenFermion`.
    Note that  the `QubitOperator`
    constructor simplifies `hamil` automatically.
    Hamiltonians are Hermitian, so after `QubitOperator`
    finishes simplifying `hamil`, the coefficient of every "term"
    of `hamil` must be real.
    """)


@app.cell
def _(QubitOperator):
    hamil = QubitOperator('X1 Y3 X1 Y1', .4) + QubitOperator('Y2 X1', .7)
    print('hamil=\n', hamil)
    return (hamil,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    So what is the purpose of this Hamiltonian `hamil`?
    The cost function to be minimized is defined as the mean value of `hamil`.
    More precisely, if $\ket{\psi}$ is the ouput of the circuit
    specified above, then the cost function equals $\bra{\psi} | H | \ket{\psi}$.
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    The initial values for parameters `#1` and `#2` to be minimized
    must also be passed in inside an input dictionary to
    the constructor of class `MeanHamilMinimizer`. Variable `all_var_nums` contains the keys
    of that dictionary.

    > Note: Results are very heavily dependent on initial x_val, probably because,
    due to the periodic nature of qubit rotations, there are many local minima
    """)


@app.cell
def _():
    init_var_num_to_rads = {1: 1., 2: 3.}
    all_var_nums = init_var_num_to_rads.keys()
    return all_var_nums, init_var_num_to_rads


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    For convenience, we define a function `case()` that creates an
    object of `MeanHamilMinimizer`, asks that object to minimize the cost function,
    and then `case()` returns the final result of that minimization process.
    As advertised at the beginning of this notebook, we
    use various sub-methods of `scipy.optimize.minimize`
    """)


@app.cell
def _(
    MeanHamilMinimizer,
    MeanHamil_native,
    all_var_nums,
    file_prefix,
    fun_name_to_fun,
    hamil,
    init_var_num_to_rads,
    np,
    num_qbits,
):
    num_samples = 0
    print_hiatus = 25
    verbose = False
    np.random.seed(1234)

    emp_mhamil = MeanHamil_native(file_prefix, num_qbits, hamil,
                all_var_nums, fun_name_to_fun, simulator_name='SEO_simulator', num_samples=num_samples)
    targ_mhamil = MeanHamil_native(file_prefix, num_qbits, hamil,
                all_var_nums, fun_name_to_fun, simulator_name='SEO_simulator') # zero samples
    def case(**kwargs):
        return MeanHamilMinimizer(emp_mhamil, targ_mhamil,
                     all_var_nums, init_var_num_to_rads,
                     print_hiatus, verbose).find_min(minlib='scipy', **kwargs)

    return case, emp_mhamil


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    We focus on two cases, num_samples=0 and num_samples > 0.
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    When `MeanHamil` is told that
    num_samples=0, it does no sampling. It just calculates
    the mean value of `hamil` "exactly', using the exact
    final state vector calculated by Qubiter's `SEO_simulator` class
    """)


@app.cell
def _(case, emp_mhamil):
    min_method = 'Powell'
    emp_mhamil.num_samples = 0
    case(method=min_method)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    When num_samples > 0, Qubiter calculates the final state vector
    of the circuit, then it samples that num_samples times,
    obtains an empirical probability distribution from that,
    and then it calculates the mean value of `hamil`
    using that empirical distribution
    """)


@app.cell
def _(case, emp_mhamil):
    min_method_1 = 'Powell'
    emp_mhamil.num_samples = 1000
    case(method=min_method_1)


@app.cell
def _(case):
    # very sensitive to eps, seems to be hitting discontinuity
    min_method_2 = 'CG'
    num_sample = 0
    case(options={'disp': True, 'eps': 0.01})


if __name__ == "__main__":
    app.run()
