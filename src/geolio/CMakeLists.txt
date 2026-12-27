if(COMMAND geolio_begin_file)
    geolio_begin_file()
endif()
set(CURRENT_LIB_NAME ${PROJECT_NAME})
set(CURRENT_LIB_ALIAS_NAME ${PROJECT_NAME}::geolio)

# Root of the public include tree: headers are included as <geolio/...>, so the
# include directory is <repo>/src.  Modules inherit this variable and expose it.
get_filename_component(GEOLIO_INCLUDE_ROOT "${CMAKE_CURRENT_SOURCE_DIR}/.." ABSOLUTE)
include(GeolioModule)

# The final shared library: consumers keep linking Geolio::geolio.  Its sources
# are the OBJECT libraries created by the module CMakeLists.txt files below.
add_library(${CURRENT_LIB_NAME}
        SHARED
)
add_library(${CURRENT_LIB_ALIAS_NAME} ALIAS ${CURRENT_LIB_NAME})

target_include_directories(${CURRENT_LIB_NAME}
        PUBLIC
        # Build
        $<BUILD_INTERFACE:${GEOLIO_INCLUDE_ROOT}>
        # Install
        $<INSTALL_INTERFACE:include>
)

########################################################################################################################
# Modules
########################################################################################################################
# Modules are added in dependency order: a module's DEPENDS in geolio_add_module()
# must name modules added before it.  Each module's own CMakeLists.txt decides
# whether it is built (currently only MIQ, gated by GEOLIO_ENABLE_COMISO); a
# disabled module simply does not register a target.
add_subdirectory(common)
add_subdirectory(directional)
add_subdirectory(CubeCover) # Reuses directional frame matching and edge holonomy.
add_subdirectory(mesh) # Required before high_order, local_operation_optimization and motorcycle.
add_subdirectory(geogram_plus)
add_subdirectory(high_order)
add_subdirectory(io)
add_subdirectory(local_operation_optimization)
add_subdirectory(LpCVT)
add_subdirectory(MIQ)
add_subdirectory(motorcycle)
add_subdirectory(geobox) # Must follow io, directional, LpCVT, motorcycle, local_operation_optimization and optional MIQ.

# Link every enabled module into the shared library.  PUBLIC keeps the modules'
# usage requirements (include directories, feature macros, public third-party
# targets such as libigl) visible to consumers of Geolio::geolio, as before.
get_property(geolio_module_targets GLOBAL PROPERTY GEOLIO_MODULE_TARGETS)
target_link_libraries(${CURRENT_LIB_NAME}
        PUBLIC
        ${geolio_module_targets}
        ${PROJECT_NAME}::third_party
)

if(COMMAND geolio_end_file)
    geolio_end_file()
endif()
