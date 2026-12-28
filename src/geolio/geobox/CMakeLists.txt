if(COMMAND geolio_begin_file)
    geolio_begin_file()
endif()
set(MODULE_TARGET ${PROJECT_NAME}_geobox)

geolio_add_module(geobox
        DEPENDS common CubeCover directional io LpCVT motorcycle local_operation_optimization
)

if(TARGET ${PROJECT_NAME}::NRosy)
    target_link_libraries(${MODULE_TARGET} PUBLIC ${PROJECT_NAME}::NRosy)
endif()

# The MIQ application is registered only when MIQ itself is built.  Linking the
# module propagates GEOLIO_ENABLE_MIQ to this target's translation units, so
# the #ifdef guards in application/register_applications.h match the library.
if(TARGET ${PROJECT_NAME}::MIQ)
    target_link_libraries(${MODULE_TARGET} PUBLIC ${PROJECT_NAME}::MIQ)
endif()

# Directory of the texture images bundled with GeoBox: the texture picker starts
# there and the default texture image lives in it.  Recorded at configure time so
# the viewer finds it whatever its working directory is.
target_compile_definitions(${MODULE_TARGET} PRIVATE
        GEOLIO_TEXTURES_DIR="${CMAKE_CURRENT_SOURCE_DIR}/textures"
)

if(COMMAND geolio_end_file)
    geolio_end_file()
endif()
