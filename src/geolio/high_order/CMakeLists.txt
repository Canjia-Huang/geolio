# high_order is header-only: expose an INTERFACE target carrying its dependencies.
geolio_add_module(high_order
        HEADER_ONLY
        DEPENDS common mesh
)
