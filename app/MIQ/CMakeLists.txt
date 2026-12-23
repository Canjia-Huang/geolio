# Built only when the MIQ module exists, i.e. when GEOLIO_ENABLE_COMISO is ON.
if(NOT TARGET Geolio::MIQ)
    return()
endif()

set(CURRENT_APP_NAME MIQ)

add_executable(${CURRENT_APP_NAME}
        main.cpp
)

target_link_libraries(${CURRENT_APP_NAME}
        PRIVATE
        Geolio::geolio
)