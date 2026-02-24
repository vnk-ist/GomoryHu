#ifndef __BUCKETS_H__
#define __BUCKETS_H__

#include <climits>

#include "block.h"
#include <algorithm>

//#define BUCKETS_QUEUE

template <typename Type> class MyQueueBuf
{
public:
	MyQueueBuf(int _block_size) : block_size(_block_size), FIRST_FREE(NULL) {}
	~MyQueueBuf()
	{
		while (FIRST_FREE) { Block* tmp = FIRST_FREE; FIRST_FREE = FIRST_FREE->next; free(tmp); }
	}

	struct Block
	{
		Block* prev;
		Block* next;
		Type arr[1]; // actual size is block_size
	};

	int block_size;
	Block* FIRST_FREE;
};

template <typename Type> class MyQueue
{
public:
	MyQueue() : buf(NULL) {}
	~MyQueue();
	void init() { buf = NULL; }
	void init(MyQueueBuf<Type>* buf);
	void destruct();

	int size() { return item_num; }
	Type* alloc();
	void add(Type t); // add to the end
	Type remove_from_front(); // assumes size() > 0
	Type remove_from_end(); // assumes size() > 0
	void reset();
	void move_to(MyQueue<Type>& q);

	struct Iterator
	{
		Iterator(MyQueue<Type>& _q) : q(_q), num_queried(0), START(_q.START), start(_q.start), start_last(_q.start_last) {}
		int size() { return q.item_num - num_queried; }
		Type get_from_front();
	private:
		MyQueue<Type>& q;
		int num_queried;
		typename MyQueueBuf<Type>::Block* START;
		Type* start;
		Type* start_last;
	};

private:
	typedef typename MyQueueBuf<Type>::Block Block; 

	int item_num;
	// capital letters used for blocks, small letters for pointers inside blocks
	Block* START; 
	Block* END;

	Type* start;
	Type* end;
	Type* start_last;
	Type* end_last;

	MyQueueBuf<Type>* buf;
};


template <typename Type> inline void MyQueue<Type>::reset()
{
	if (!buf) return;
	END->next = buf->FIRST_FREE;
	buf->FIRST_FREE = START->next;
	END = START;
	START->next = NULL;
	end = start = &START->arr[0];
	start_last = end_last = &START->arr[buf->block_size];
	item_num = 0;
}

template <typename Type> inline void MyQueue<Type>::move_to(MyQueue<Type>& q)
{
	memcpy(&q, this, sizeof(MyQueue<Type>));
	init();
}

template <typename Type> inline void MyQueue<Type>::init(MyQueueBuf<Type>* _buf)
{
	if (buf)
	{
		assert(buf == _buf);
		return;
	}
	buf = _buf;
	if (buf->FIRST_FREE)
	{
		START = END = buf->FIRST_FREE;
		buf->FIRST_FREE = buf->FIRST_FREE->next;
	}
	else
	{
		START = END = (Block*) malloc(sizeof(Block) + (size_t)(buf->block_size-1)*sizeof(Type));
	}
	START->prev = START->next = NULL;
	start = end = &START->arr[0];
	start_last = end_last = &START->arr[buf->block_size];
	item_num = 0;
}

template <typename Type> inline void MyQueue<Type>::destruct()
{
	if (!buf) return;
	while (START) { Block* tmp = START; START = START->next; tmp->next = buf->FIRST_FREE; buf->FIRST_FREE = tmp; }
	buf = NULL;
}

template <typename Type> inline MyQueue<Type>::~MyQueue()
{
	destruct();
}

template <typename Type> inline void MyQueue<Type>::add(Type t)
{
	if (end == end_last)
	{
		if (buf->FIRST_FREE)
		{
			END->next = buf->FIRST_FREE;
			buf->FIRST_FREE = buf->FIRST_FREE->next;
		}
		else
		{
			END->next = (Block*) malloc(sizeof(Block) + (size_t)(buf->block_size-1)*sizeof(Type));
		}
		END->next->prev = END;
		END = END->next;
		END->next = NULL;
		end = &END->arr[0];
		end_last = &END->arr[buf->block_size];
	}

	item_num ++;
	*end ++ = t;
}

template <typename Type> inline Type* MyQueue<Type>::alloc()
{
	if (end == end_last)
	{
		if (buf->FIRST_FREE)
		{
			END->next = buf->FIRST_FREE;
			buf->FIRST_FREE = buf->FIRST_FREE->next;
		}
		else
		{
			END->next = (Block*) malloc(sizeof(Block) + (size_t)(buf->block_size-1)*sizeof(Type));
		}
		END->next->prev = END;
		END = END->next;
		END->next = NULL;
		end = &END->arr[0];
		end_last = &END->arr[buf->block_size];
	}

	item_num ++;
	return end ++;
}

template <typename Type> inline Type MyQueue<Type>::remove_from_front()
{
	if (start == start_last)
	{
		Block* tmp = START;
		START = START->next;
		tmp->next = buf->FIRST_FREE;
		buf->FIRST_FREE = tmp;
		START->prev = NULL;
		start = &START->arr[0];
		start_last = &START->arr[buf->block_size];
	}

	item_num --;
	return *start ++;
}

template <typename Type> inline Type MyQueue<Type>::Iterator::get_from_front()
{
	if (start == start_last)
	{
		START = START->next;
		start = &START->arr[0];
		start_last = &START->arr[q.buf->block_size];
	}
	num_queried ++;
	return *start ++;
}

template <typename Type> inline Type MyQueue<Type>::remove_from_end()
{
	if (end == &END->arr[0])
	{
		Block* tmp = END;
		END = END->prev;
		tmp->next = buf->FIRST_FREE;
		buf->FIRST_FREE = tmp;
		END->next = NULL;
		end = end_last = &END->arr[buf->block_size];
	}

	item_num --;
	return *(-- end);
}


////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////


template <typename Type> class MyList
{
public:
	struct P
	{
		Type t;
		P* next;
	};

	void reset()
	{
		p_first = NULL;
	}
	void add(Type t, DBlock<P>* buf)
	{
		P* p = buf->New();
		p->t = t;
		p->next = p_first;
		p_first = p;
	}
	Type remove(DBlock<P>* buf)
	{
		P* p = p_first;
		p_first = p->next;
		Type t = p->t;
		buf->Delete(p);
		return t;
	}
	bool is_empty() { return (p_first == NULL); }

	////////////////////////////////////////////////////////////////////////
private:

	P* p_first;
};


template <typename Type> class MyListX
{
public:
	struct P
	{
		Type t[16];
		P* next;
	};

	void reset()
	{
		p_first = NULL;
		num_first = (int)((sizeof(P::t) / sizeof(Type)));
	}
	void add(Type t, DBlock<P>* buf)
	{
		if (num_first < (int)((sizeof(P::t) / sizeof(Type))))
		{
			p_first->t[num_first ++] = t;
		}
		else
		{
			P* p = buf->New();
			p->t[0] = t;
			num_first = 1;
			p->next = p_first;
			p_first = p;
		}
	}
	Type remove(DBlock<P>* buf)
	{
		Type t = p_first->t[-- num_first];
		if (num_first == 0)
		{
			P* p = p_first;
			p_first = p->next;
			num_first = (int)((sizeof(P::t) / sizeof(Type)));
			buf->Delete(p);
		}
		return t;
	}
	bool is_empty() { return (p_first == NULL); }

	////////////////////////////////////////////////////////////////////////
private:

	P* p_first;
	int num_first;
};

////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////

// T should be a class with operations "bool T::is_empty()" and "void T::reset()"
template <typename T> class Buckets
{
public:
	Buckets() : buckets(NULL), Kmin(INT_MAX), Kmax(-INT_MAX) {}
	~Buckets() { if (buckets) free(buckets); }
	void alloc(int D) // allows buckets[1], .... buckets[D]
	{
		if (!buckets) { int d = 0; N = 32; buckets = (T*) malloc(          ((size_t)N)*sizeof(T)); while (d < N) buckets[d ++].reset(); }
		if (N < D+1)  { int d = N; N += D; buckets = (T*) realloc(buckets, ((size_t)N)*sizeof(T)); while (d < N) buckets[d ++].reset(); }
	}

	T& operator [](int d) { return buckets[d]; }
		
	bool is_empty() { return Kmin > Kmax; }
	bool is_empty(int d) { return buckets[d].is_empty(); }

	void touch(int d) { if (Kmin > d) Kmin = d; if (Kmax < d) Kmax = d; }
	void touch_min(int d) { if (Kmin > d) Kmin = d; }
	void touch_max(int d) { if (Kmax < d) Kmax = d; }

	int _min_level() { return Kmin; }
	int _max_level() { return Kmax; }
	void inc_min_level() { assert(buckets[Kmin].is_empty()); Kmin ++; }
	void dec_max_level() { assert(buckets[Kmax].is_empty()); Kmax --; }
	int min_level()
	{
		for (;;Kmin++) { if (Kmin > Kmax) { Kmin = INT_MAX; Kmax = -INT_MAX; break; } if (!buckets[Kmin].is_empty()) break; }
		return Kmin;
	}
	int max_level()
	{
		for (;;Kmax--) { if (Kmin > Kmax) { Kmin = INT_MAX; Kmax = -INT_MAX; break; } if (!buckets[Kmax].is_empty()) break; }
		return Kmax;
	}

private:
	T* buckets;
	int N;
	int Kmin, Kmax;
};



#endif

