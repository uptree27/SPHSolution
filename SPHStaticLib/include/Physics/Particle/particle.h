#pragma once
#include <array>
#include <type_traits>
#include <cstddef>

namespace Physics::ParticleSys
{
    template<typename Real, size_t Dim>
    class Particle
    {
        static_assert(std::is_floating_point_v<Real>,
            "Particle template type must be floating point.");
        static_assert(Dim >= 1 && Dim <= 3,
            "Dim must be 1, 2, or 3.");

    public:
        using Vec = std::array<Real, Dim>;

        Particle() = default;

		Particle(const Vec& position, Real mass, Real h = 1.0)//这是参数，调用时传入的值，position和mass没有默认值，所以必须传入
			: pos_(position), vel_{}, a_{}, mass_(mass), h_(h), rho_(0), p_(0)//这是成员变量，初始化列表
        {
        }

        // position
		//const access不能改值，只读
        const Vec& position() const { return pos_; }
		//set access可以改值，这里可以配合position()使用
        void set_position(const Vec& p) { pos_ = p; }

        //直接改值，可写
        Vec& pos() { return pos_; }
        //只读
		const Vec& pos() const { return pos_; }

        Real x() const { return pos_[0]; }
        Real y() const { return Dim >= 2 ? pos_[1] : Real(0); }
        Real z() const { return Dim == 3 ? pos_[2] : Real(0); }

        // velocity
        const Vec& velocity() const { return vel_; }
        void set_velocity(const Vec& v) { vel_ = v; }
        //直接改值
        Vec& vel() { return vel_; }
		const Vec& vel() const { return vel_; }


        void add_velocity(const Vec& dv)
        {
            for (size_t i = 0; i < Dim; ++i)
                vel_[i] += dv[i];
        }
        Real vx() const { return vel_[0]; }
        Real vy() const { return Dim >= 2 ? vel_[1] : Real(0); }
        Real vz() const { return Dim == 3 ? vel_[2] : Real(0); }

        // acceleration
        const Vec& acceleration() const { return a_; }
        void set_acceleration(const Vec& acc) { a_ = acc; }

        Vec& acc() { return a_; }
		const Vec& acc() const { return a_; }

        // 常量版本（只读）
        const Real ax() const { return a_[0]; }
        const Real ay() const { return Dim >= 2 ? a_[1] : Real(0); }
        const Real az() const { return Dim == 3 ? a_[2] : Real(0); }

        // 非常量版本（可修改）
        Real& ax() { return a_[0]; }
		//Real& ay() { return Dim >= 2 ? a_[1] : Real(0); }//这样写有问题，a_[1]是引用，real(0)是值，所以最终返回值
        // Real& az() { return Dim == 3 ? a_[2] : Real(0); }//条件运算符必须返回相同类型，所以编译器将 a_[1] 也转换为值
		Real& ay()
        {
            static_assert(Dim >= 2, "ay() is only available for 2D and 3D");
            return a_[1];
        }
        Real& az()
        {
            static_assert(Dim == 3, "az() is only available for 3D");
            return a_[2];
		}

        // mass
        Real mass() const { return mass_; }
        void set_mass(Real m) { mass_ = m; }

        // smoothing length
        Real h() const { return h_; }
        void set_h(Real h) { h_ = h; }

        // density
        Real& rho()  { return rho_; }
        const Real& rho() const { return rho_; }
        void set_rho(Real rho) { rho_ = rho; }

        // pressure
		//学习总结：当后面articleType::Particle是const类型时，只能调用const版本的成员函数,只能读不能写
		// 如果是非const类型的Particle对象，则可以调用非const版本的成员函数，进行读写操作
		// 对于rho和p这类物理量，通常需要在求解过程中进行更新和修改，这时候的Particle对象必须是非const的，
        // 调用非const版本的rho()和p()函数。
		//所以这里提供了const和非const两个版本的p()函数，rho也是一样的道理
        Real& p()  { return p_; }
        const Real& p() const { return p_; }
        void set_p(Real pressure) { p_ = pressure; }

    private:
        Vec pos_{};
        Vec vel_{};
        Vec a_{};
        Real mass_{ 0 };
        Real h_{ 1.0 };
        Real rho_{ 0 };
        Real p_{ 0 };
    };

} // namespace Physics::ParticleSys
