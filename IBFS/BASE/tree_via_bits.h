
#include <cstdint>
#if __has_include(<bit>)
  #include <bit>
#endif

#if defined(_MSC_VER)
  #include <intrin.h>
#endif

#if defined(__cpp_lib_bitops) && __cpp_lib_bitops >= 201907L
	#define COUNTR_ZERO std::countr_zero

#elif defined(_MSC_VER)
	inline int COUNTR_ZERO(uint64_t x) noexcept {
		unsigned long idx;
		_BitScanForward64(&idx, x);
		return static_cast<int>(idx);
	}

#elif defined(__GNUC__) || defined(__clang__)
	#define COUNTR_ZERO	__builtin_ctzll

#else
	inline int COUNTR_ZERO(uint64_t x) noexcept {
	    int n = 0;
	    while ((x & 1u) == 0) {
		++n;
		x >>= 1;
	    }
	    return n;
	}
#endif


////////////////////////////////////////////////////////////////////////////////////////////////









#define RESET_CHILDREN_0(i) nodes[i]._children = 0
#define RESET_CHILDREN_1(i) { unsigned int p; for (p=0; p<=((NODE_DEGREE(i)-1) >> 6); p++) nodes[i].children[p] = 0; }

#define _ADD_CHILD_0(i, arc_index)    nodes[i]._children                   |= 1ULL << (arc_index)
#define _ADD_CHILD_1(i, arc_index)    nodes[i].children[(arc_index) >> 6]  |= 1ULL << ((arc_index) & 0x3F)

#define _REMOVE_CHILD_0(i, arc_index)    nodes[i]._children                   &= ~(1ULL << (arc_index))
#define _REMOVE_CHILD_1(i, arc_index)    nodes[i].children[(arc_index) >> 6]  &= ~(1ULL << ((arc_index) & 0x3F))

#define _IS_CHILD_0(i, arc_index)    (nodes[i]._children                   & (1ULL << (arc_index)))
#define _IS_CHILD_1(i, arc_index)    (nodes[i].children[(arc_index) >> 6]  & (1ULL << ((arc_index) & 0x3F)))

#define RESET_CHILDREN(i) \
	if (BASE && nodes[i].external_children) RESET_CHILDREN_1(i)\
	else                                    RESET_CHILDREN_0(i);

#define _ADD_CHILD(i, arc_index) \
	if (BASE && nodes[i].external_children) _ADD_CHILD_1(i, arc_index);\
	else                                    _ADD_CHILD_0(i, arc_index);

#define _REMOVE_CHILD(i, arc_index) \
	if (BASE && nodes[i].external_children) _REMOVE_CHILD_1(i, arc_index);\
	else                                    _REMOVE_CHILD_0(i, arc_index);

#define _IS_CHILD(i, arc_index) \
	(  ((BASE && ((nodes[i].external_children) ? _IS_CHILD_1(i, arc_index) : _IS_CHILD_0(i, arc_index) )))\
	|| (!BASE                                 && _IS_CHILD_0(i, arc_index))  )


//#define _FOR_TREE_CHILDREN(i, a, arc_index, X) for (arc_index=0, a=FIRST_ARC(i); a<LAST_ARC(i); arc_index ++, a++) if (_IS_CHILD(i, arc_index)) { X }

#define _FOR_TREE_CHILDREN(i, a, arc_index, X) { \
	uint64_t* children;\
	int ppp, ppp_max;\
	if (BASE && nodes[i].external_children) { children = nodes[i].children;  ppp_max = ((NODE_DEGREE(i)-1) >> 6); }\
	else { children = &nodes[i]._children; ppp_max = 0; }\
	for (ppp=arc_index=0; ppp<=ppp_max; ppp++)\
	{\
		uint64_t ccc = *children ++;\
		while ( ccc )\
		{\
			int rrr = COUNTR_ZERO(ccc); ccc &= ~(1ULL << rrr);\
			arc_index = (ppp << 6) + rrr;\
			a = FIRST_ARC(i) + arc_index;\
			X\
		}\
	} }


