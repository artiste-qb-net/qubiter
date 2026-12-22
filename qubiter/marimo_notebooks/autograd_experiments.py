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
    # Autograd experiments

    **References**
    * https://github.com/HIPS/autograd/blob/master/docs/tutorial.md
    * https://github.com/HIPS/autograd/blob/master/docs/updateguide.md

    abbreviations:
    * ax= axis
    * dwrt= derivative with respect to
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Example of @primitive usage
    """)


@app.cell
def _():
    import autograd.numpy as anp
    from autograd import grad, jacobian
    from autograd.extend import primitive, defvjp

    return anp, defvjp, grad, jacobian, primitive


@app.function
def fun(x, y, z):
    """
    x : float
    y: float
    z : bool
    
    """
    return x * y**2 if z else y**2


@app.function
def d_fun(x, y, z, dwrt):
    if z:
        if dwrt == 0:
            return y**2
        elif dwrt == 1:
            return 2*x*y
        else:
            assert False, 'z not differentiable'
    else:
        if dwrt == 0:
            return 0.
        elif dwrt == 1:
            return 2*y
        else:
            assert False, 'z not differentiable'


@app.cell
def _(grad):
    fun_x = grad(fun, 0)
    fun_y = grad(fun, 1)
    return fun_x, fun_y


@app.cell
def _(fun_x, fun_y):
    for _z in [True, False]:
        print(fun_x(0.5, 0.1, _z) - d_fun(0.5, 0.1, _z, dwrt=0))
        print(fun_y(0.5, 0.1, _z) - d_fun(0.5, 0.1, _z, dwrt=1))


@app.cell
def _(primitive):
    @primitive
    def pfun(x, y, z):
        return fun(x, y, z)

    return (pfun,)


@app.cell
def _(defvjp, pfun):
    defvjp(pfun,
           lambda ans, x, y, z: lambda g: g*d_fun(x, y, z, 0),  # g and pfun scalars
           lambda ans, x, y, z: lambda g: g*d_fun(x, y, z, 1),
           argnums=[0, 1])


@app.cell
def _(grad, pfun):
    pfun_x = grad(pfun, 0)
    pfun_y = grad(pfun, 1)
    return pfun_x, pfun_y


@app.cell
def _(pfun_x, pfun_y):
    for _z in [True, False]:
        print(pfun_x(0.5, 0.1, _z) - d_fun(0.5, 0.1, _z, 0))
        print(pfun_y(0.5, 0.1, _z) - d_fun(0.5, 0.1, _z, 1))


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Storing Pauli matrices
    """)


@app.cell
def _(anp):
    sigx = anp.array([[0, 1],[1,0]])
    sigx
    return (sigx,)


@app.cell
def _(anp):
    sigy = anp.array([[0, -1j],[1j,0]])
    sigy
    return (sigy,)


@app.cell
def _(anp):
    sigz = anp.array([[1, 0],[0, -1]])
    sigz
    return (sigz,)


@app.cell
def _(anp, sigx, sigy, sigz):
    sig_all = anp.vstack([sigx, sigy, sigz])
    sig_all
    return (sig_all,)


@app.cell
def _(anp, sig_all):
    sig_all_1 = anp.reshape(sig_all, (3, 2, 2)).transpose(1, 2, 0)
    sig_all_1
    return (sig_all_1,)


@app.cell
def _(anp, sig_all_1):
    ex = anp.array([1, 0, 0])
    ey = anp.array([0, 1, 0])
    ez = anp.array([0, 0, 1])
    sigx_ = anp.dot(sig_all_1, ex)
    sigy_ = anp.dot(sig_all_1, ey)
    sigz_ = anp.dot(sig_all_1, ez)
    print('sigx_=\n', sigx_)
    print('sigy_=\n', sigy_)
    print('sigz_=\n', sigz_)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## rot1, single parameter rotation
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    $ U = e^{i\sigma_3\theta_3} = C + i\sigma_3 S$

    $S = \sin\theta_3, C = \cos \theta_3$

    $\frac{dU}{dt} = \dot{\theta}_3(-S + i\sigma_3 C)$
    """)


@app.cell
def _(anp, sig_all_1):
    def rot1(t, ax):
        assert ax in [1, 2, 3]
        return anp.eye(2) * anp.cos(t) + 1j * sig_all_1[:, :, ax - 1] * anp.sin(t)

    return (rot1,)


@app.cell
def _(anp, sig_all_1):
    def rot1_t(t, ax):
        assert ax in [1, 2, 3]
        return -anp.eye(2) * anp.sin(t) + 1j * sig_all_1[:, :, ax - 1] * anp.cos(t)

    return (rot1_t,)


@app.cell
def _(anp, jacobian, rot1):
    def d_auto_rot1(t, ax):
        assert  ax in [1, 2, 3]
        def rot1r(t, ax):
            return anp.real(rot1(t, ax))
        def rot1i(t, ax):
            return anp.imag(rot1(t, ax))
        return jacobian(rot1r, 0)(t, ax) + 1j*jacobian(rot1i, 0)(t, ax)

    return (d_auto_rot1,)


@app.cell
def _(d_auto_rot1, rot1_t):
    for ax in range(1, 4):
        print(d_auto_rot1(.5, 1) - rot1_t(.5, 1))


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## arbitrary 2-dim unitary (4 parameters)
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    $ U = e^{i\sigma_k\theta_k} = C +
    i\sigma_k \frac{\theta_k}{\theta} S$

    $\theta = \sqrt{\theta_k\theta_k},
    S = \sin\theta, C = \cos \theta$

    $\frac{dU}{dt}=-S \frac{\theta_k}{\theta}
    \dot{\theta_k}+ i\sigma_k\dot{\theta_r}
    \left[\frac{\theta_k\theta_r}{\theta^2} C+
    \frac{S}{\theta}(-\frac{\theta_k\theta_r}{\theta^2}+\delta_{k, r})\right]$
    """)


@app.cell
def _(anp, sig_all_1):
    def u2(*tlist):
        assert len(tlist) == 4
        t = anp.sqrt(tlist[1] ** 2 + tlist[2] ** 2 + tlist[3] ** 2)
        tvec = anp.array([tlist[1] / t, tlist[2] / t, tlist[3] / t])
        out = anp.eye(2) * anp.cos(t) + 1j * anp.dot(sig_all_1, tvec) * anp.sin(t)
        return anp.exp(1j * tlist[0]) * out

    return (u2,)


@app.cell
def _(anp, sig_all_1, u2):
    def d_u2(dwrt, *tlist):
        assert dwrt in range(4)
        assert len(tlist) == 4
        if dwrt == 0:
            return 1j * u2(*tlist)
        dwrt = dwrt - 1
        t = anp.sqrt(tlist[1] ** 2 + tlist[2] ** 2 + tlist[3] ** 2)
        tvec = anp.array([tlist[1] / t, tlist[2] / t, tlist[3] / t])
        dotted_vec = tvec * tvec[dwrt] * anp.cos(t) + anp.sin(t) / t * (-tvec * tvec[dwrt] + anp.eye(3)[dwrt, :])
        out = -anp.sin(t) * tvec[dwrt] * anp.eye(2) + 1j * anp.dot(sig_all_1, dotted_vec)
        return anp.exp(1j * tlist[0]) * out

    return (d_u2,)


@app.cell
def _(u2):
    u2(.1, .2, .3, .4)


@app.cell
def _(rot1, u2):
    u2(0., 0., 0., .4) - rot1(.4, ax=3)


@app.cell
def _(anp, jacobian, u2):
    def d_auto_u2(dwrt, *tlist):
        def u2r(*tlist):
            return anp.real(u2(*tlist))
        def u2i(*tlist):
            return anp.imag(u2(*tlist))
        return jacobian(u2r, dwrt)(*tlist) + 1j*jacobian(u2i, dwrt)(*tlist)

    return (d_auto_u2,)


@app.cell
def _(d_auto_u2):
    for _dwrt in range(4):
        print(d_auto_u2(_dwrt, 0.0, 0.0, 0.0, 0.5))


@app.cell
def _(rot1_t):
    rot1_t(.5, ax=3)


@app.cell
def _(anp, d_auto_u2, d_u2):
    _tlist = [0.3, 1.1, 0.7, 0.5]
    for _dwrt in range(4):
        print(anp.linalg.norm(d_auto_u2(_dwrt, *_tlist) - d_u2(_dwrt, *_tlist)))


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## u2 as primitive
    """)


@app.cell
def _(anp, primitive, u2):
    @primitive
    def pu2r(*tlist):
        return anp.real(u2(*tlist))
    @primitive
    def pu2i(*tlist):
        return anp.imag(u2(*tlist))
    def pu2(*tlist):
        return pu2r(*tlist) + 1j*pu2i(*tlist)

    return pu2i, pu2r


@app.cell
def _(anp, d_u2, defvjp, pu2i, pu2r):
    defvjp(pu2r,
           lambda ans, *tlist: lambda g: anp.sum(g*anp.real(d_u2(0, *tlist))), # g.shape==pu2r.shape
           lambda ans, *tlist: lambda g: anp.sum(g*anp.real(d_u2(1, *tlist))),
           lambda ans, *tlist: lambda g: anp.sum(g*anp.real(d_u2(2, *tlist))),
           lambda ans, *tlist: lambda g: anp.sum(g*anp.real(d_u2(3, *tlist))),
           argnums=range(4))
    defvjp(pu2i,
           lambda ans, *tlist: lambda g: anp.sum(g*anp.imag(d_u2(0, *tlist))), # g.shape==pu2i.shape
           lambda ans, *tlist: lambda g: anp.sum(g*anp.imag(d_u2(1, *tlist))),
           lambda ans, *tlist: lambda g: anp.sum(g*anp.imag(d_u2(2, *tlist))),
           lambda ans, *tlist: lambda g: anp.sum(g*anp.imag(d_u2(3, *tlist))),
           argnums=range(4))


@app.cell
def _(jacobian, pu2i, pu2r):
    def d_auto_pu2(dwrt, *tlist):
        assert dwrt in range(4)
        return jacobian(pu2r, dwrt)(*tlist) + 1j*jacobian(pu2i, dwrt)(*tlist)

    return (d_auto_pu2,)


@app.cell
def _(anp, d_auto_pu2, d_u2):
    _tlist = [0.1, 0.2, 0.3, 0.4]
    for _dwrt in range(4):
        print(anp.linalg.norm(d_auto_pu2(_dwrt, *_tlist) - d_u2(_dwrt, *_tlist)))


if __name__ == "__main__":
    app.run()
