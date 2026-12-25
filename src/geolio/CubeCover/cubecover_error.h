#ifndef GEOLIO_CUBECOVER_ERROR_H
#define GEOLIO_CUBECOVER_ERROR_H

#include <geolio/common/log.h>

namespace geolio::cubecover_detail {
    /**
     * @brief Logs a CubeCover failure once at its origin and throws the same exception.
     * @tparam Exception Concrete exception type.
     * @param[in] error Exception whose message is sent to the default logger.
     * @param[in] location Source of the failure, forwarded by validation helpers.
     * @throws Exception Always.
     */
    template <typename Exception>
    [[noreturn]] void fail(
        const Exception& error, const LOG::detail::SourceLocation& location = {}
    ) {
        LOG::ERROR<const char*>("{}",error.what(),location);
        throw error;
    }
}

#endif // GEOLIO_CUBECOVER_ERROR_H
