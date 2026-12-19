#include "cfdx/core/linalg/native_multifrontal_kp.h"

bool native_kp_certificate_links_across_translation_units() {
    namespace detail = cfdx::core::native_multifrontal_detail;
    const detail::CSR matrix{1,{0,1},{0},{2.0}};
    const auto certificate = detail::certify(matrix,{2.0},{1.0},{1.0});
    return certificate.proved && certificate.bound < 1e-14L;
}
