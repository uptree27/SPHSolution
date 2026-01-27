#include <filesystem>
namespace fs = std::filesystem;

namespace Physics::Post
{
    template<typename T, size_t Dim>
    void VTKWriter<T, Dim>::write(const ParticleSys::particleSystem<T, Dim>& system, size_t step)
    {
        fs::create_directories(_folder);

        std::string filename = _folder + "/frame_" + std::to_string(step) + ".vtu";
        std::ofstream file(filename);

        const size_t N = system.size();

        file << "<?xml version=\"1.0\"?>\n";
        file << "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n";
        file << "<UnstructuredGrid>\n";
        file << "<Piece NumberOfPoints=\"" << N << "\" NumberOfCells=\"0\">\n";

        // ---- Points ----
        file << "<Points>\n";
        file << "<DataArray type=\"Float32\" NumberOfComponents=\"3\" format=\"ascii\">\n";
        for (size_t i = 0; i < N; ++i)
        {
            //auto p = system.pos(i); 实际上会拷贝 Vec（去掉 const），
            // 这在读取场景是 OK，但如果想直接修改原粒子数据，就不能：因为你修改的是拷贝，不会写回原数据。
			//这相当于更改了复制的内容，不会影响原来的数据。
			//所以这里可以用 auto& 引用，避免不必要的拷贝。避免不必要的拷贝是内存限制型问题性能优化的一个重要手段。
            auto& p = system.pos(i);
            if constexpr (Dim == 1)
                file << p[0] << " 0 0 ";
            else if constexpr (Dim == 2)
                file << p[0] << " " << p[1] << " 0 ";
            else
                file << p[0] << " " << p[1] << " " << p[2] << " ";
        }
        file << "\n</DataArray>\n";
        file << "</Points>\n";

        // ---- Velocity vector ----
        file << "<PointData>\n";

        file << "<DataArray Name=\"velocity\" NumberOfComponents=\"3\" type=\"Float32\" format=\"ascii\">\n";
        for (size_t i = 0; i < N; ++i)
        {
            auto& v = system.vel(i);
            if constexpr (Dim == 1)
                file << v[0] << " 0 0 ";
            else if constexpr (Dim == 2)
                file << v[0] << " " << v[1] << " 0 ";
            else
                file << v[0] << " " << v[1] << " " << v[2] << " ";
        }
        file << "\n</DataArray>\n";

        // ---- Density ----
        file << "<DataArray Name=\"rho\" type=\"Float32\" format=\"ascii\">\n";
        for (size_t i = 0; i < N; ++i)
			//system是const对象，所以只能调用const方法
            file << system.rho(i) << " ";
        file << "\n</DataArray>\n";

        // ---- Pressure ----
        file << "<DataArray Name=\"pressure\" type=\"Float32\" format=\"ascii\">\n";
        for (size_t i = 0; i < N; ++i)
            //system是const对象，所以只能调用const方法
            file << system.p(i) << " ";
        file << "\n</DataArray>\n";

        file << "</PointData>\n";

        file << "</Piece>\n</UnstructuredGrid>\n</VTKFile>\n";

        file.close();
    }
}

