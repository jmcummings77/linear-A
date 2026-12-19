#include "matrix.h"
#include <assert.h>
#include <math.h>

static void test_restarted_solve(void) {
    size_t offsets[] = {0, 2, 3}, indices[] = {0, 1, 1};
    double values[] = {3, 1, 2}, b[] = {5, 4};
    sparse_matrix a = {0};
    matrix_gmres_result r = {0};
    assert(m_csr_create(2, 2, 3, offsets, indices, values, &a) == M_OK);
    assert(m_csr_gmres(&a, b, 2, 1, 1e-10, 0, 100, 0, 1, &r) == M_OK);
    assert(r.reason == 0 && r.restart_count > 0);
    assert(fabs(r.x[0] - 1) < 1e-8 && fabs(r.x[1] - 2) < 1e-8);
    assert(r.residuals[r.iterations] < 1e-9 && r.estimated_residuals[0] == r.residuals[0]);
    assert(m_csr_gmres(&a, b, 2, 1, 1e-10, 0, 100, 0, 1, &r) == M_ARGUMENT);
    m_gmres_free(&r);
    m_gmres_free(&r);

    assert(m_csr_gmres(&a, b, 2, 0, 1e-10, 0, 100, 0, 0, &r) == M_ARGUMENT);
    assert(m_csr_gmres(&a, b, 2, 2, 1e-10, 0, 0, 0, 1, &r) == M_OK);
    assert(r.reason == 1 && r.iterations == 0 && r.iterates[0] == 0);
    m_gmres_free(&r);
    m_csr_free(&a);

    size_t empty[] = {0};
    assert(m_csr_create(0, 0, 0, empty, NULL, NULL, &a) == M_OK);
    assert(m_csr_gmres(&a, NULL, 0, 2, 1e-10, 0, 10, 0, 1, &r) == M_OK);
    assert(r.reason == 0);
    m_gmres_free(&r);
    m_csr_free(&a);
}

static void test_failed_restart_keeps_last_accepted_state(void) {
    /* From b = e2 the first update gives x = (0, 1/2). Applying ILU to the
       next direction, parallel to (-1/2, 1/2), overflows at the tiny pivot. */
    size_t offsets[] = {0, 2, 3}, indices[] = {0, 1, 1};
    size_t diagonal_offsets[] = {0, 1, 2}, diagonal_indices[] = {0, 1};
    double values[] = {1, 1, 1}, diagonal[] = {1e-320, 1}, b[] = {0, 1};
    sparse_matrix a = {0}, d = {0};
    matrix_ilu0 factor = {0};
    assert(m_csr_create(2, 2, 3, offsets, indices, values, &a) == M_OK);
    assert(m_csr_create(2, 2, 2, diagonal_offsets, diagonal_indices, diagonal, &d) == M_OK);
    assert(m_ilu0_create(&d, &factor) == M_OK);
    m_csr_free(&d);

    for (int capture = 0; capture <= 1; capture++) {
        matrix_gmres_result r = {0};
        assert(m_csr_gmres_preconditioned(&a, b, 2, 1, 1e-10, 0, 10, 0, capture,
                                          &factor, &r) == M_OK);
        assert(r.reason == 3 && r.iterations == 1);
        assert(r.restart_count == 1 && r.restarts[0] == 1);
        assert(r.x[0] == 0 && fabs(r.x[1] - 0.5) < 1e-15);
        assert(r.residuals[0] == 1 && r.estimated_residuals[0] == 1);
        assert(fabs(r.residuals[1] - sqrt(0.5)) < 1e-15);
        assert(fabs(r.estimated_residuals[1] - sqrt(0.5)) < 1e-15);
        if (capture) {
            assert(r.iterates[0] == 0 && r.iterates[1] == 0);
            assert(r.iterates[2] == r.x[0] && r.iterates[3] == r.x[1]);
        } else {
            assert(r.iterates == NULL);
        }
        m_gmres_free(&r);
    }
    m_ilu0_free(&factor);
    m_csr_free(&a);
}

int main(void) {
    test_restarted_solve();
    test_failed_restart_keeps_last_accepted_state();
    return 0;
}
