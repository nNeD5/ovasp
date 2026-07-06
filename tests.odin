package ovasp

import "core:fmt"
import "core:testing"

compare_geom :: proc(geom1, geom2: Geometry) -> bool {
	if geom1.a != geom2.a do return false
	if geom1.b != geom2.b do return false
	if geom1.c != geom2.c do return false
	if len(geom1.sites) != len(geom2.sites) do return false
	for _, i in geom1.sites {
		if geom1.sites[i].specie   != geom2.sites[i].specie do return false
		if geom1.sites[i].pos != geom2.sites[i].pos do return false
	}
	return true
}

@(test)
test_parse_geometry_file :: proc(t: ^testing.T) {
    geom, err := parse_geometry_file("tests/poscar_examples/POSCAR_direct")
	geom_expected := Geometry{
		a = {2.460000, 0.000000, 0.000000},
		b = {-1.230000, 2.130422, 0.000000},
		c = {0.000000,  0.000000, 15.000000},
		sites = {
			{ {0, 0, 7.5}, .C, },
			{	{-0.00000123, 1.420282043474, 7.5}, .C, },
		},
	}
	testing.expect(t, err == nil, fmt.tprintf("failed parse struct {}", err))
	testing.expect(t, compare_geom(geom, geom_expected), fmt.tprintf("expected struct {} get {}", geom_expected, geom))
}
