from scipy.linalg import cossin
from qubiter.UnitaryMat import *


class CS_Decomp:

    @staticmethod
    def get_csd(unitary_mats):
        """
        This function does a CS (cosine-sine) decomposition (by calling the
        LAPACK function cuncsd.f. The old C++ Qubiter called zggsvd.f
        instead) of each unitary matrix in the list of arrays unitary_mats.
        This function is called by the constructor of the class Node and is
        fundamental for decomposing a unitary matrix into multiplexors and
        diagonal unitaries.

        Parameters
        ----------
        unitary_mats : list(np.ndarray)

        Returns
        -------
        list(np.ndarray), list(np.ndarray), list(np.ndarray)

        """
        block_size = unitary_mats[0].shape[0]
        num_mats = len(unitary_mats)
        for mat in unitary_mats:
            assert mat.shape == (block_size, block_size)
        if block_size == 1:
            left_mats = None
            right_mats = None
            vec = np.array([unitary_mats[k][0, 0]
                            for k in range(0, num_mats)])
            vec1 = vec[0] * np.ones((num_mats,))
            if np.linalg.norm(vec - vec1) < 1e-6:
                central_mats = None
            else:
                c_vec = np.real(vec)
                s_vec = np.imag(vec)
                central_mats = np.arctan2(s_vec, c_vec)
        else:
            # Henning Dekant constructed a python wrapper for LAPACK's cuncsd.f
            # via the python application f2py. Thanks Henning!
            #
            # Port note (2025): the f2py wrapper (cuncsd_sq, not on PyPI)
            # has been replaced by scipy.linalg.cossin (scipy >= 1.5),
            # which wraps the same LAPACK family (uncsd) natively.
            # scipy's convention is X = U [[C, -S], [S, C]] V^H whereas
            # Qubiter's multiplexor convention is [[C, S], [-S, C]], so
            # theta is negated below.

            left_mats = []
            central_mats = []
            right_mats = []

            for mat in unitary_mats:
                dim = mat.shape[0]
                assert dim % 2 == 0
                hdim = dim >> 1  # half dimension

                (u1, u2), theta, (v1t, v2t) = cossin(
                    mat, p=hdim, q=hdim, separate=True)

                left_mats.append(u1)
                left_mats.append(u2)
                central_mats.append(-theta)
                right_mats.append(v1t)
                right_mats.append(v2t)
        return left_mats, central_mats, right_mats


if __name__ == "__main__":
    from qubiter.FouSEO_writer import *
    from qubiter.quantum_CSD_compiler.MultiplexorSEO_writer import *

    def main():
        print("\ncs decomp example-------------")
        num_qbits = 2
        num_rows = 1 << num_qbits
        mat = FouSEO_writer.fourier_trans_mat(num_rows)
        assert UnitaryMat.is_unitary(mat)
        left_mats, central_mats, right_mats = CS_Decomp.get_csd([mat])
        # print('left mats\n', left_mats)
        # print('central_mats\n', central_mats)
        # print('right_mats\n', right_mats)

        left = np.zeros((num_rows, num_rows), dtype=complex)
        half_nrows = num_rows // 2
        left[0:half_nrows, 0:half_nrows] = left_mats[0]
        left[half_nrows:num_rows, half_nrows:num_rows] = left_mats[1]
        # print('left', left)

        right = np.zeros((num_rows, num_rows), dtype=complex)
        right[0:half_nrows, 0:half_nrows] = right_mats[0]
        right[half_nrows:num_rows, half_nrows:num_rows] = right_mats[1]

        center = MultiplexorSEO_writer.mp_mat(central_mats[0])
        # print('center', center)
        mat_prod = np.dot(np.dot(left, center), right)
        # print('mat\n', mat)
        # print('mat_prod\n', mat_prod)
        err = np.linalg.norm(mat - mat_prod)
        print('err=', err)

    main()


