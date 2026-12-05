from functools import reduce
from operator import xor


def xor_sum(values):
    return reduce(xor, values, 0)


def binary_rank(vectors):
    pivots = {}
    for vector in vectors:
        while vector:
            highest = vector.bit_length()
            if highest not in pivots:
                pivots[highest] = vector
                break
            vector ^= pivots[highest]
    return len(pivots)


def nonzero_kernel_vector(vectors):
    pivots = {}
    for index, vector in enumerate(vectors):
        combination = 1 << index
        while vector:
            highest = vector.bit_length()
            if highest not in pivots:
                pivots[highest] = vector, combination
                break
            previous, mask = pivots[highest]
            vector ^= previous
            combination ^= mask
        else:
            return combination
    raise AssertionError('Expected a nonzero kernel vector')


def coordinates(basis):
    table = {0: 0}
    for index, element in enumerate(basis):
        assert element not in table
        table.update({value ^ element: mask | (1 << index)
                      for value, mask in table.items()})
    return table


def field_basis(elements, initial=()):
    basis = list(initial)
    span = set(coordinates(basis))
    for element in elements:
        if element not in span:
            basis.append(element)
            span |= {value ^ element for value in span}
    return basis


def check(block_size, modulus):
    order = 4 * block_size
    size = 1 << order

    def multiply(left, right):
        result = 0
        while right:
            if right & 1:
                result ^= left
            right >>= 1
            left <<= 1
            if left & size:
                left ^= modulus
        return result

    def power(value, exponent):
        result = 1
        while exponent:
            if exponent & 1:
                result = multiply(result, value)
            exponent >>= 1
            value = multiply(value, value)
        return result

    assert all(power(element, size - 1) == 1 for element in range(1, size))
    small = [element for element in range(size) if power(element, 2**block_size) == element]
    middle = [element for element in range(size) if power(element, 2**(2*block_size)) == element]
    assert len(small) == 2**block_size and len(middle) == 2**(2*block_size)
    first = field_basis(small)
    second_scalar = next(element for element in middle if element not in set(small))
    third_scalar = next(element for element in range(size) if element not in set(middle))
    middle_basis = first + [multiply(second_scalar, element) for element in first]
    flag_basis = middle_basis + [multiply(third_scalar, element) for element in first]
    full_basis = field_basis(range(size), flag_basis)
    representation = coordinates(full_basis)
    frobenius = [[power(vector, 2**index) for index in range(order)] for vector in full_basis]
    heights = [2*block_size]*block_size + [3*block_size]*block_size + [order]*(2*block_size)
    column_mask = size - 1

    def columns(matrix):
        return [(matrix >> (column*order)) & column_mask for column in range(order)]

    for distance in range(1, order + 1):
        terms = order - distance + 1
        generators = []
        for residue in range(min(block_size, terms)):
            group = list(range(residue, terms, block_size))
            if len(group) == 1:
                generators.extend({residue: value} for value in middle_basis)
                continue
            first_index, second_index, *tail = group
            first_power = power(second_scalar, 2**first_index)
            second_power = power(second_scalar, 2**second_index)
            delta = first_power ^ second_power
            assert delta
            inverse = power(delta, size - 2)

            def solve(total, weighted, extras):
                remainder = total ^ xor_sum(extras.values())
                weighted ^= xor_sum(multiply(value, power(second_scalar, 2**index))
                                    for index, value in extras.items())
                right = multiply(weighted ^ multiply(first_power, remainder), inverse)
                return {**extras, first_index: remainder ^ right, second_index: right}

            generators.extend(solve(value, 0, {}) for value in middle_basis)
            generators.extend(solve(0, value, {}) for value in flag_basis)
            generators.extend(solve(0, 0, {index: value}) for index in tail for value in full_basis)

        matrices = []
        for coefficients in generators:
            vectors = [representation[xor_sum(multiply(value, powers[index])
                                              for index, value in coefficients.items())]
                       for powers in frobenius]
            assert all(vector < 2**height for vector, height in zip(vectors, heights))
            matrices.append(xor_sum(vector << (order*index) for index, vector in enumerate(vectors)))
        dimension = sum(heights[:terms])
        assert len(matrices) == binary_rank(matrices) == dimension
        prefix_mask = (1 << (order*(terms-1))) - 1
        witness_mask = nonzero_kernel_vector(matrix & prefix_mask for matrix in matrices)
        witness = xor_sum(matrix for index, matrix in enumerate(matrices)
                          if (witness_mask >> index) & 1)
        assert binary_rank(columns(witness)) == distance

        exhaustive = ''
        if block_size == 1:
            minimum = min(binary_rank(columns(matrix)) for matrix in coordinates(matrices) if matrix)
            assert minimum == distance
            exhaustive = f'; all {(1 << dimension) - 1} nonzero words: minimum rank {minimum}'
        print(f'q=2 e={block_size} d={distance}: support and dimension {dimension}; rank {distance} witness{exhaustive}')


if __name__ == '__main__':
    for block_size, modulus in [(1, 0x13), (2, 0x11b), (3, 0x1053)]:
        check(block_size, modulus)
