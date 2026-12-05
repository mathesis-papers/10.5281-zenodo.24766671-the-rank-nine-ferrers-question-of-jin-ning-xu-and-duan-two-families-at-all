from verify import binary_rank, nonzero_kernel_vector, xor_sum


def remainder(dividend, divisor):
    while dividend.bit_length() >= divisor.bit_length():
        dividend ^= divisor << (dividend.bit_length() - divisor.bit_length())
    return dividend


def gcd(left, right):
    while right:
        left, right = right, remainder(left, right)
    return left


class BinaryField:
    def __init__(self, degree):
        self.degree = degree
        self.size = 1 << degree
        for modulus in range(self.size | 1, self.size << 1, 2):
            self.modulus = modulus
            if all(gcd(self.power(2, 1 << index) ^ 2, modulus) == 1
                   for index in range(1, degree // 2 + 1)):
                assert self.power(2, self.size) == 2
                break
        else:
            raise AssertionError('No irreducible polynomial')

    def multiply(self, left, right):
        product = xor_sum(left << index for index in range(right.bit_length()) if right & (1 << index))
        return remainder(product, self.modulus)

    def power(self, value, exponent):
        result = 1
        while exponent:
            if exponent & 1:
                result = self.multiply(result, value)
            value = self.multiply(value, value)
            exponent >>= 1
        return result

    def subfield(self, degree):
        exponent = (self.size - 1) // ((1 << degree) - 1)
        values = {0}
        for value in range(1, self.size):
            values.add(self.power(value, exponent))
            if len(values) == 1 << degree:
                assert all(self.power(element, 1 << degree) == element for element in values)
                return sorted(values)
        raise AssertionError('Subfield size not reached')


def extend(field, scalars, candidates, prefix=(), limit=None):
    basis = list(prefix)
    span = list(basis)
    if limit is None:
        limit = field.degree
    for candidate in candidates:
        if len(basis) == limit:
            break
        block = [field.multiply(candidate, scalar) for scalar in scalars]
        rank = binary_rank(span + block)
        if rank > len(span):
            assert rank == len(span) + len(block)
            basis.extend(block)
            span.extend(block)
    assert len(basis) == limit
    return basis


def masked_kernel(columns):
    pivots = {}
    for index, column in enumerate(columns):
        combination = 1 << index
        while column:
            highest = column.bit_length()
            if highest not in pivots:
                pivots[highest] = column, combination
                break
            reduced, mask = pivots[highest]
            column ^= reduced
            combination ^= mask
        else:
            yield combination


def converter(basis):
    pivots = {}
    for index, vector in enumerate(basis):
        mask = 1 << index
        while vector.bit_length() in pivots:
            reduced, previous = pivots[vector.bit_length()]
            vector ^= reduced
            mask ^= previous
        assert vector
        pivots[vector.bit_length()] = vector, mask

    def convert(vector):
        result = 0
        while vector:
            reduced, previous = pivots[vector.bit_length()]
            vector ^= reduced
            result ^= previous
        return result

    return convert


def check(heights, block_size, divisor, mode):
    order = len(heights) * block_size
    field = BinaryField(order)
    standard_basis = [1 << index for index in range(order)]
    ground = extend(field, [1], field.subfield(block_size), limit=block_size)
    if mode == 'powers':
        input_basis = extend(field, ground, [1, 2] + standard_basis)
        output_basis = [field.power(2, index) for index in range(order)]
    else:
        short_count = sum(height < len(heights) for height in heights)
        middle = field.subfield(divisor * block_size)
        middle_basis = extend(field, ground, middle, limit=divisor * block_size)
        prefix = middle_basis[:short_count * block_size]
        input_basis = extend(field, ground, standard_basis, prefix=prefix)
        output_basis = extend(field, middle_basis, [1] + standard_basis)

    represent = converter(output_basis)
    heights = [height * block_size for height in heights for _ in range(block_size)]
    input_powers = [[field.power(value, 1 << exponent) for value in input_basis]
                    for exponent in range(order)]
    width_mask = (1 << order) - 1
    forbidden = xor_sum((width_mask ^ ((1 << height) - 1)) << (order * index)
                        for index, height in enumerate(heights))
    polynomials = [xor_sum(represent(field.multiply(coeff, value)) << (order * index)
                           for index, value in enumerate(powers))
                   for powers in input_powers for coeff in standard_basis]

    def first_columns(matrix, count):
        return matrix & ((1 << (order * count)) - 1)

    for count in range(1, order + 1):
        candidates = polynomials[:order * count]
        kernel = masked_kernel(matrix & forbidden for matrix in candidates)
        basis = [xor_sum(matrix for index, matrix in enumerate(candidates) if mask & (1 << index))
                 for mask in kernel]
        dimension = sum(heights[:count])
        assert all(not (matrix & forbidden) for matrix in basis)
        assert len(basis) == binary_rank(first_columns(matrix, count) for matrix in basis) == dimension
        mask = nonzero_kernel_vector(first_columns(matrix, count - 1) for matrix in basis)
        witness = xor_sum(matrix for index, matrix in enumerate(basis) if mask & (1 << index))
        rank = binary_rank((witness >> (order * index)) & width_mask for index in range(order))
        assert rank == order - count + 1
    print(f'q=2 e={block_size}, heights={heights[::block_size]}: support, systematic dimension and rank witnesses at all {order} distances')


if __name__ == '__main__':
    check([3, 4, 5, 5, 5], 1, None, 'powers')
    check([3, 4, 6, 6, 6, 6], 2, 2, 'subfield')
    check([3, 6, 7, 9, 9, 9, 9, 9, 9], 2, 3, 'subfield')
