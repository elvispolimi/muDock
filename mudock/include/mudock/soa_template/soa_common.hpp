#pragma once

/*
 * Definitions of SoA common parameters for SoA class generators
 */

#include <array>
#include <boost/preprocessor.hpp>
#include <cassert>
#include <concepts>
#include <cstdint>
#include <span>
#include <tuple>
#include <type_traits>
#include <utility>

// CUDA attributes
#if defined(__CUDACC__) || defined(__HIPCC__)
  #define SOA_HOST_ONLY   __host__
  #define SOA_DEVICE_ONLY __device__
  #define SOA_HOST_DEVICE __host__ __device__
  #define SOA_INLINE      __forceinline__
#else
  #define SOA_HOST_ONLY
  #define SOA_DEVICE_ONLY
  #define SOA_HOST_DEVICE
  #define SOA_INLINE inline __attribute__((always_inline))
#endif

// Exception throwing (or willful crash in kernels)
#if defined(__CUDACC__) && defined(__CUDA_ARCH__)

  #define SOA_THROW_OUT_OF_RANGE(A, I, R)                             \
    {                                                                 \
      printf("%s: index %d out of range %d\n", (A), (I.value_), (R)); \
      __trap();                                                       \
    }

#elif defined(__HIPCC__) && defined(__HIP_DEVICE_COMPILE__)

  #define SOA_THROW_OUT_OF_RANGE(A, I, R)                             \
    {                                                                 \
      printf("%s: index %d out of range %d\n", (A), (I.value_), (R)); \
      abort();                                                        \
    }

#else
  #define SOA_THROW_OUT_OF_RANGE(A, I, R) \
    { mudock::soa::detail::throwOutOfRangeError<decltype(I)::mode>((A), (I), (R)); }
#endif

/* Declare scalars (one value shared across the whole SoA) and columns (one value per element). */
#define _VALUE_TYPE_SCALAR      0
#define _VALUE_TYPE_COLUMN      1
#define _VALUE_TYPE_BLOCK       2
#define _VALUE_LAST_COLUMN_TYPE _VALUE_TYPE_COLUMN

namespace mudock::soa {

  // Indices use 32 bits and are limited to 2G entries.
  using size_type = int32_t;
  // Byte counts use size_t to avoid an artificial limit.
  using byte_size_type = std::size_t;

  enum class SoAColumnType { scalar = _VALUE_TYPE_SCALAR, column = _VALUE_TYPE_COLUMN };

  namespace RestrictQualify {
    constexpr bool enabled  = true;
    constexpr bool disabled = false;
    constexpr bool Default  = enabled;
  } // namespace RestrictQualify

  namespace RangeChecking {

    enum class Mode { Disabled, Enabled };

    constexpr Mode disabled = Mode::Disabled;
    constexpr Mode enabled  = Mode::Enabled;

    constexpr Mode Default = enabled;

  } // namespace RangeChecking

  template<typename T, bool RESTRICT_QUALIFY>
  struct add_restrict {};

  template<typename T>
  struct add_restrict<T, RestrictQualify::enabled> {
    using Value            = T;
    using Pointer          = T* __restrict__;
    using Reference        = T& __restrict__;
    using ConstValue       = const T;
    using PointerToConst   = const T* __restrict__;
    using ReferenceToConst = const T& __restrict__;
  };

  template<typename T>
  struct add_restrict<T, RestrictQualify::disabled> {
    using Value            = T;
    using Pointer          = T*;
    using Reference        = T&;
    using ConstValue       = const T;
    using PointerToConst   = const T*;
    using ReferenceToConst = const T&;
  };

  // Matryoshka template to avoid commas inside macros
  template<std::size_t ALIGNMENT>
  struct LayoutParameters {
    template<bool ALIGNMENT_ENFORCEMENT>
    struct AlignmentEnforcement {
      template<template<std::size_t, bool> typename T>
      using Layout = T<ALIGNMENT, ALIGNMENT_ENFORCEMENT>;
    };
  };

  template<SoAColumnType COLUMN_TYPE, typename T>
  struct SoAParametersImpl {
    static constexpr SoAColumnType columnType = COLUMN_TYPE;

    using ValueType  = std::remove_cvref_t<T>;
    using ScalarType = T;

    using ConstType = SoAParametersImpl<columnType, const ValueType>;
    friend ConstType;

    SoAParametersImpl() = default;

    SOA_HOST_DEVICE SOA_INLINE constexpr SoAParametersImpl(ScalarType* addr): addr_(addr) {}

    SOA_HOST_DEVICE
    SOA_INLINE constexpr SoAParametersImpl(SoAParametersImpl<COLUMN_TYPE, ValueType> const& params)
        : addr_(const_cast<ScalarType*>(params.addr_)) {}

    SOA_HOST_DEVICE SOA_INLINE ScalarType* data() const { return addr_; }

    ScalarType* addr_ = nullptr;
  };

  // Parameter sets for scalar and column fields.
  template<SoAColumnType COLUMN_TYPE, typename T>
    requires std::same_as<std::remove_const_t<T>, T>
  using SoAConstParametersImpl = SoAParametersImpl<COLUMN_TYPE, const T>;

  // Matryoshka template to avoid commas inside macros
  template<SoAColumnType COLUMN_TYPE>
  struct SoAConstParameters_ColumnType {
    template<typename T>
    using DataType = SoAConstParametersImpl<COLUMN_TYPE, T>;
  };

  // Matryoshka template to avoid commas inside macros
  template<SoAColumnType COLUMN_TYPE>
  struct SoAParameters_ColumnType {
    template<typename T>
    using DataType = SoAParametersImpl<COLUMN_TYPE, T>;
  };

  template<typename COLUMN>
  struct Tuple {
    using Type = std::tuple<COLUMN, size_type>;
  };

  template<typename COLUMN>
  struct ConstTuple {
    using Type = std::tuple<typename COLUMN::ConstType, size_type>;
  };

  // Helper converting a const parameter set to a non-const parameter set, to be used only in the constructor of non-const "element"
  namespace {
    template<typename T>
    constexpr inline std::remove_const_t<T>* non_const_ptr(T* p) {
      return const_cast<std::remove_const_t<T>*>(p);
    }
  } // namespace

  template<SoAColumnType COLUMN_TYPE, typename T>
  SOA_HOST_DEVICE SOA_INLINE constexpr SoAParametersImpl<COLUMN_TYPE, T>
      const_cast_SoAParametersImpl(SoAConstParametersImpl<COLUMN_TYPE, T> const& o) {
    return SoAParametersImpl<COLUMN_TYPE, T>{non_const_ptr(o.addr_)};
  }

  // Helper template managing the value at index idx within a column.
  // The optional compile time alignment parameter enables informing the
  // compiler of alignment (enforced by caller).
  template<SoAColumnType COLUMN_TYPE,
           typename T,
           byte_size_type ALIGNMENT,
           bool RESTRICT_QUALIFY = RestrictQualify::disabled>
  class SoAValue {
  public:
    using Restr      = add_restrict<T, RESTRICT_QUALIFY>;
    using Val        = typename Restr::Value;
    using Ptr        = typename Restr::Pointer;
    using Ref        = typename Restr::Reference;
    using PtrToConst = typename Restr::PointerToConst;
    using RefToConst = typename Restr::ReferenceToConst;

    SOA_HOST_DEVICE SOA_INLINE SoAValue(size_type i, T* col): idx_(i), col_(col) {}

    SOA_HOST_DEVICE SOA_INLINE SoAValue(size_type i, SoAParametersImpl<COLUMN_TYPE, T> params)
        : idx_(i), col_(params.addr_) {}

    SOA_HOST_DEVICE SOA_INLINE Ref operator()() {
      // Ptr type will add the restrict qualifyer if needed
      Ptr col = col_;
      return col[idx_];
    }

    SOA_HOST_DEVICE SOA_INLINE RefToConst operator()() const {
      // PtrToConst type will add the restrict qualifyer if needed
      PtrToConst col = col_;
      return col[idx_];
    }

    SOA_HOST_DEVICE SOA_INLINE Ptr operator&() { return &col_[idx_]; }

    SOA_HOST_DEVICE SOA_INLINE PtrToConst operator&() const { return &col_[idx_]; }

    using valueType = Val;

    static constexpr auto valueSize = sizeof(T);

  private:
    size_type idx_;
    T* col_;
  };

  // Matryoshka template to avoid commas inside macros
  template<SoAColumnType COLUMN_TYPE>
  struct SoAValue_ColumnType {
    template<typename T>
    struct DataType {
      template<byte_size_type ALIGNMENT>
      struct Alignment {
        template<bool RESTRICT_QUALIFY>
        using Value = SoAValue<COLUMN_TYPE, T, ALIGNMENT, RESTRICT_QUALIFY>;
      };
    };
  };

  // Helper template managing a const value at index idx within a column.
  template<SoAColumnType COLUMN_TYPE,
           typename T,
           byte_size_type ALIGNMENT,
           bool RESTRICT_QUALIFY = RestrictQualify::disabled>
  class SoAConstValue {
  public:
    using Restr       = add_restrict<T, RESTRICT_QUALIFY>;
    using Val         = typename Restr::Value;
    using Ptr         = typename Restr::Pointer;
    using Ref         = typename Restr::Reference;
    using PtrToConst  = typename Restr::PointerToConst;
    using RefToConst  = typename Restr::ReferenceToConst;
    using Params      = SoAParametersImpl<COLUMN_TYPE, T>;
    using ConstParams = SoAConstParametersImpl<COLUMN_TYPE, T>;

    SOA_HOST_DEVICE SOA_INLINE SoAConstValue(size_type i, const T* col): idx_(i), col_(col) {}

    SOA_HOST_DEVICE SOA_INLINE SoAConstValue(size_type i, SoAParametersImpl<COLUMN_TYPE, T> params)
        : idx_(i), col_(params.addr_) {}

    SOA_HOST_DEVICE SOA_INLINE SoAConstValue(size_type i, SoAConstParametersImpl<COLUMN_TYPE, T> params)
        : idx_(i), col_(params.addr_) {}

    SOA_HOST_DEVICE SOA_INLINE RefToConst operator()() const {
      // Ptr type will add the restrict qualifyer if needed
      PtrToConst col = col_;
      return col[idx_];
    }

    SOA_HOST_DEVICE SOA_INLINE const T* operator&() const { return &col_[idx_]; }

    using valueType                 = T;
    static constexpr auto valueSize = sizeof(T);

  private:
    size_type idx_;
    const T* col_;
  };

  // Matryoshka template to avoid commas inside macros
  template<SoAColumnType COLUMN_TYPE>
  struct SoAConstValue_ColumnType {
    template<typename T>
    struct DataType {
      template<byte_size_type ALIGNMENT>
      struct Alignment {
        template<bool RESTRICT_QUALIFY>
        using ConstValue = SoAConstValue<COLUMN_TYPE, T, ALIGNMENT, RESTRICT_QUALIFY>;
      };
    };
  };

  // Helper function to compute aligned size
  // this is an integer division -> it rounds size to the next multiple of alignment
  constexpr inline byte_size_type alignSize(byte_size_type size, byte_size_type alignment) {
    assert(alignment > 0 && "Alignment for SoA must be > 0");
    return ((size + alignment - 1) / alignment) * alignment;
  }

} // namespace mudock::soa

#define SOA_SCALAR(TYPE, NAME)       (_VALUE_TYPE_SCALAR, TYPE, NAME, ~)
#define SOA_COLUMN(TYPE, NAME)       (_VALUE_TYPE_COLUMN, TYPE, NAME, ~)
#define SOA_BLOCK(NAME, LAYOUT_NAME) (_VALUE_TYPE_BLOCK, NAME, LAYOUT_NAME)

/* Iterate on the macro MACRO and return the result as a comma separated list, converting
   the boost sequence into tuples and then into list */
#define _ITERATE_ON_ALL_COMMA(MACRO, DATA, ...) \
  BOOST_PP_TUPLE_ENUM(BOOST_PP_SEQ_TO_TUPLE(_ITERATE_ON_ALL(MACRO, DATA, __VA_ARGS__)))

/* Iterate MACRO on all elements of the boost sequence */
#define _ITERATE_ON_ALL(MACRO, DATA, ...) \
  BOOST_PP_SEQ_FOR_EACH(MACRO, DATA, BOOST_PP_VARIADIC_TO_SEQ(__VA_ARGS__))

/* Select scalar or column code while generating a layout. */
#define _SWITCH_ON_TYPE(VALUE_TYPE, IF_SCALAR, IF_COLUMN) \
  BOOST_PP_IF(BOOST_PP_EQUAL(VALUE_TYPE, _VALUE_TYPE_SCALAR), IF_SCALAR, IF_COLUMN)

// Extract the type, name and layout from a block specification
#define _BLOCK_GET_TYPE(SPEC)   BOOST_PP_TUPLE_ELEM(0, SPEC)
#define _BLOCK_GET_NAME(SPEC)   BOOST_PP_TUPLE_ELEM(1, SPEC)
#define _BLOCK_GET_LAYOUT(SPEC) BOOST_PP_TUPLE_ELEM(2, SPEC)

// Check if argument is a block specification
#define _IS_BLOCK(SPEC) BOOST_PP_LESS_EQUAL(_BLOCK_GET_TYPE(SPEC), _VALUE_TYPE_BLOCK)

// Execute MACRO if specification is a block specification, otherwise do nothing
#define _EXEC_IF_BLOCK(SPEC, MACRO, ARGS) BOOST_PP_IF(_IS_BLOCK(SPEC), MACRO ARGS, BOOST_PP_EMPTY())

#define _APPLY_ONLY_FOR_SCALAR(VALUE_TYPE, CODE) \
  BOOST_PP_IF(BOOST_PP_EQUAL(VALUE_TYPE, _VALUE_TYPE_SCALAR), CODE, )

#define _APPLY_FOR_NON_SCALAR(VALUE_TYPE, CODE) \
  BOOST_PP_IF(BOOST_PP_EQUAL(VALUE_TYPE, _VALUE_TYPE_SCALAR), , CODE)

/* Produces text input token if input sequence is not empty */
#define _APPEND_TOKEN_1(PARAM_NAME)
#define _APPEND_TOKEN_0(PARAM_NAME)    PARAM_NAME
#define _APPEND_TOKEN(SEQ, PARAM_NAME) BOOST_PP_CAT(_APPEND_TOKEN_, BOOST_PP_IS_EMPTY(SEQ))(PARAM_NAME)

/* Appends comma if input sequence is not empty */
#define _APPEND_COMMA_1(SEQ)
#define _APPEND_COMMA_0(SEQ) , BOOST_PP_SEQ_ENUM(SEQ)
#define _APPEND_COMMA(SEQ)   BOOST_PP_CAT(_APPEND_COMMA_, BOOST_PP_IS_EMPTY(SEQ))(SEQ)

/* Appends list initializer token ":" if input sequence is not empty */
#define _APPEND_LIST_INIT_1(SEQ)
#define _APPEND_LIST_INIT_0(SEQ) : BOOST_PP_SEQ_ENUM(SEQ)
#define _APPEND_LIST_INIT(SEQ) BOOST_PP_CAT(_APPEND_LIST_INIT_, BOOST_PP_IS_EMPTY(SEQ))(SEQ)

namespace mudock::soa {

  /* Column accessors: templates implementing the global accesors (soa::x() and soa::x(index) */
  enum class SoAAccessType : bool { mutableAccess, constAccess };

  template<typename, SoAColumnType, SoAAccessType, byte_size_type, bool>
  struct SoAColumnAccessorsImpl {};

  // TODO from Eric Cano:
  //   - add alignment support
  //   - SFINAE-based const/non const variants

  // Column
  template<typename T, byte_size_type alignment, bool restrictQualify>
  struct SoAColumnAccessorsImpl<T,
                                SoAColumnType::column,
                                SoAAccessType::mutableAccess,
                                alignment,
                                restrictQualify> {
    SOA_HOST_DEVICE SOA_INLINE
        SoAColumnAccessorsImpl(const SoAParametersImpl<SoAColumnType::column, T>& params, size_type size)
        : params_(params), size_(size) {}
    SOA_HOST_DEVICE SOA_INLINE std::span<T> operator()() { return std::span<T>(params_.addr_, size_); }

    using NoParamReturnType = std::span<T>;
    using ParamReturnType   = T&;
    SOA_HOST_DEVICE SOA_INLINE T& operator()(size_type index) { return params_.addr_[index]; }

  private:
    SoAParametersImpl<SoAColumnType::column, T> params_;
    size_type size_ = 0;
  };

  // Const column
  template<typename T, byte_size_type alignment, bool restrictQualify>
  struct SoAColumnAccessorsImpl<T,
                                SoAColumnType::column,
                                SoAAccessType::constAccess,
                                alignment,
                                restrictQualify> {
    SOA_HOST_DEVICE SOA_INLINE
        SoAColumnAccessorsImpl(const SoAConstParametersImpl<SoAColumnType::column, T>& params, size_type size)
        : params_(params), size_(size) {}
    SOA_HOST_DEVICE SOA_INLINE std::span<const T> operator()() const {
      return std::span<const T>(params_.addr_, size_);
    }
    using NoParamReturnType = std::span<const T>;
    using ParamReturnType   = const T&;
    SOA_HOST_DEVICE SOA_INLINE T const& operator()(size_type index) const { return params_.addr_[index]; }

  private:
    SoAConstParametersImpl<SoAColumnType::column, T> params_;
    const size_type size_ = 0;
  };

  // Scalar
  template<typename T, byte_size_type alignment, bool restrictQualify>
  struct SoAColumnAccessorsImpl<T,
                                SoAColumnType::scalar,
                                SoAAccessType::mutableAccess,
                                alignment,
                                restrictQualify> {
    SOA_HOST_DEVICE SOA_INLINE
        SoAColumnAccessorsImpl(const SoAParametersImpl<SoAColumnType::scalar, T>& params)
        : params_(params) {}
    SOA_HOST_DEVICE SOA_INLINE T& operator()() { return *params_.addr_; }
    using NoParamReturnType = T&;
    using ParamReturnType   = void;
    SOA_HOST_DEVICE SOA_INLINE void operator()(size_type index [[maybe_unused]]) const {
      assert(false && "Indexed access impossible for SoA scalars.");
    }

  private:
    SoAParametersImpl<SoAColumnType::scalar, T> params_;
  };

  // Const scalar
  template<typename T, byte_size_type alignment, bool restrictQualify>
  struct SoAColumnAccessorsImpl<T,
                                SoAColumnType::scalar,
                                SoAAccessType::constAccess,
                                alignment,
                                restrictQualify> {
    SOA_HOST_DEVICE SOA_INLINE
        SoAColumnAccessorsImpl(const SoAConstParametersImpl<SoAColumnType::scalar, T>& params)
        : params_(params) {}
    SOA_HOST_DEVICE SOA_INLINE T const& operator()() const { return *params_.addr_; }
    using NoParamReturnType = T const&;
    using ParamReturnType   = void;
    SOA_HOST_DEVICE SOA_INLINE void operator()(size_type index [[maybe_unused]]) const {
      assert(false && "Indexed access impossible for SoA scalars.");
    }

  private:
    SoAConstParametersImpl<SoAColumnType::scalar, T> params_;
  };

  /* A helper template stager to avoid commas inside macros */
  template<typename T>
  struct SoAAccessors {
    template<auto columnType>
    struct ColumnType {
      template<auto accessType>
      struct AccessType {
        template<auto alignment>
        struct Alignment {
          template<auto restrictQualify>
          struct RestrictQualifier
              : public SoAColumnAccessorsImpl<T, columnType, accessType, alignment, restrictQualify> {
            using SoAColumnAccessorsImpl<T, columnType, accessType, alignment, restrictQualify>::
                SoAColumnAccessorsImpl;
          };
        };
      };
    };
  };

  /* Enum parameters allowing templated control of layout/view behaviors */
  /* Alignment enforcement verifies every column is aligned, and
   * hints the compiler that it can expect column pointers to be aligned */
  struct AlignmentEnforcement {
    static constexpr bool relaxed  = false;
    static constexpr bool enforced = true;
  };

  struct CacheLineSize {
    static constexpr byte_size_type NvidiaGPU   = 128;
    static constexpr byte_size_type IntelCPU    = 64;
    static constexpr byte_size_type AMDCPU      = 64;
    static constexpr byte_size_type ARMCPU      = 64;
    static constexpr byte_size_type defaultSize = NvidiaGPU;
  };

} // namespace mudock::soa

namespace mudock::soa::detail {

  template<RangeChecking::Mode M>
  struct IndexWithSourceLocation {
    static constexpr auto mode = M;

    SOA_HOST_DEVICE constexpr IndexWithSourceLocation(mudock::soa::size_type value) noexcept: value_{value} {}

    mudock::soa::size_type value_;
  };

  template<RangeChecking::Mode M>
  [[noreturn]] void throwOutOfRangeError(const char* message,
                                         const IndexWithSourceLocation<M>& index,
                                         mudock::soa::size_type range);

  // Helper function to check alignment of a pointer. Returns true if the pointer is not aligned to the specified alignment.
  [[noreturn]] void throwRuntimeError(const char* message);

  template<typename T>
  SOA_INLINE void checkAlignment(const T* addr, byte_size_type alignment, const char* message) {
    if (reinterpret_cast<uintptr_t>(addr) % alignment)
      throwRuntimeError(message);
  }

  // Helper struct for computing the pitch of each column
  template<typename ColumnType>
  struct ComputePitch;

  template<typename T>
  struct ComputePitch<mudock::soa::SoAParametersImpl<mudock::soa::SoAColumnType::scalar, T>> {
    SOA_HOST_DEVICE constexpr mudock::soa::byte_size_type
        operator()(mudock::soa::size_type, mudock::soa::byte_size_type alignment) const {
      return mudock::soa::alignSize(sizeof(T), alignment);
    }
  };

  template<typename T>
  struct ComputePitch<mudock::soa::SoAParametersImpl<mudock::soa::SoAColumnType::column, T>> {
    SOA_HOST_DEVICE constexpr mudock::soa::byte_size_type
        operator()(mudock::soa::size_type elements, mudock::soa::byte_size_type alignment) const {
      return mudock::soa::alignSize(elements * sizeof(T), alignment);
    }
  };

  // Helper type trait for obtaining the underlying type of an enum, or the type itself if it's not an enum
  template<typename T>
  struct EnumTraits {
    using type       = T;
    using value_type = T;
  };

  template<typename T>
    requires std::is_enum_v<T>
  struct EnumTraits<T> {
    using type       = T;
    using value_type = std::underlying_type_t<T>;
  };

  // Helper type trait for obtaining a span type for a column
  template<typename ColumnType>
  struct GetSpanType;

  template<typename T>
  struct GetSpanType<mudock::soa::SoAParametersImpl<mudock::soa::SoAColumnType::scalar, T>> {
    using type = std::span<T, 1>;
  };

  template<typename T>
  struct GetSpanType<mudock::soa::SoAParametersImpl<mudock::soa::SoAColumnType::column, T>> {
    using type = std::span<T>;
  };

  template<typename ColumnType>
  using SpanType = GetSpanType<ColumnType>::type;

  // Helper type trait for obtaining a const-span type for a column
  template<typename ColumnType>
  struct GetConstSpanType;

  template<typename T>
  struct GetConstSpanType<mudock::soa::SoAParametersImpl<mudock::soa::SoAColumnType::scalar, T>> {
    using type = std::span<std::add_const_t<T>, 1>;
  };

  template<typename T>
  struct GetConstSpanType<mudock::soa::SoAParametersImpl<mudock::soa::SoAColumnType::column, T>> {
    using type = std::span<std::add_const_t<T>>;
  };

  template<typename ColumnType>
  using ConstSpanType = GetConstSpanType<ColumnType>::type;

  // Helper functions for constructing a span from a column
  template<typename T>
  auto getSpanToColumn(const mudock::soa::SoAParametersImpl<mudock::soa::SoAColumnType::scalar, T>& column,
                       mudock::soa::size_type,
                       mudock::soa::byte_size_type) {
    return std::span(column.addr_, 1);
  }

  template<typename T>
  auto getSpanToColumn(const mudock::soa::SoAParametersImpl<mudock::soa::SoAColumnType::column, T>& column,
                       mudock::soa::size_type elements,
                       mudock::soa::byte_size_type) {
    return std::span(column.addr_, elements);
  }

  // Helper function for extracting the number of blocks of a layout. Falls back to 1 if the layout does not define a static member blocksNumber.
  template<typename T>
  constexpr size_type nBlocks() {
    if constexpr (requires { T::blocksNumber; })
      return T::blocksNumber;
    else
      return static_cast<size_type>(1);
  }

  // Case 1: type has blocksNumber → returns a sub-array
  template<typename T, size_type N>
    requires requires { T::blocksNumber; }
  [[nodiscard]] constexpr std::array<size_type, T::blocksNumber>
      extractSegment(const std::array<size_type, N>& sizes, size_type offset) {
    return [&]<std::size_t... I>(std::index_sequence<I...>) {
      return std::array<size_type, T::blocksNumber>{sizes[offset + I]...};
    }(std::make_index_sequence<T::blocksNumber>{});
  }

  // Case 2: fallback (single block) → returns a scalar
  template<typename T, size_type N>
    requires(!requires { T::blocksNumber; })
  [[nodiscard]] constexpr size_type extractSegment(const std::array<size_type, N>& sizes, size_type offset) {
    return sizes[offset];
  }

} // namespace mudock::soa::detail
