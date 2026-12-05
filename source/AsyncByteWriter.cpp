#include "AsyncByteWriter.h"
#include <iostream>
#include <stdexcept>
#include <utility>
using namespace std;
AsyncByteWriter::AsyncByteWriter(size_t maximum,std::function<void(char*,size_t)> output)
    :sink(std::move(output)),maximumPacketBytes(maximum) {
    if (!maximum || !sink) throw std::invalid_argument("invalid asynchronous byte writer");
    spare.reserve(2); // never allocates after a successful sink; see header bound
    worker=std::thread([this]{consume();});
}
// Normal shutdown calls finish() and handles its error. Here another failure is
// already unwinding: report the writer's error, do not replace the first one.
AsyncByteWriter::~AsyncByteWriter() {
    try {finish();}
    catch (const std::exception& error) {std::cerr << "asynchronous writer failed during shutdown: " << error.what() << std::endl;}
    catch (...) {}
}

void AsyncByteWriter::submit(const char* data,size_t size) {
    if (!size) return;
    if (!data || size>maximumPacketBytes) throw std::invalid_argument("output packet exceeds bounded writer capacity");
    std::unique_lock<std::mutex> lock(mutex);
    changed.wait(lock,[this]{return pending.empty() || closing || failure;});
    if (failure) std::rethrow_exception(failure);
    if (closing) throw std::logic_error("submit after writer finish");
    // Copy only after obtaining capacity: blocked producers own no extra packets.
    if (spare.empty()) {
        pending.emplace_back(data,data+size);
    } else {
        pending.push_back(std::move(spare.back()));spare.pop_back();
        pending.back().assign(data,data+size);
    }
    changed.notify_all();
}

void AsyncByteWriter::consume() noexcept {
    try {
        while (true) {
            Packet packet;
            {
                std::unique_lock<std::mutex> lock(mutex);
                changed.wait(lock,[this]{return closing || !pending.empty();});
                if (pending.empty()) return;
                packet=std::move(pending.front());pending.pop_front();
                changed.notify_all();
            }
            sink(packet.data(),packet.size());
            std::lock_guard<std::mutex> lock(mutex);
            spare.push_back(std::move(packet));
        }
    } catch (...) {
        std::lock_guard<std::mutex> lock(mutex);
        failure=std::current_exception();closing=true;pending.clear();spare.clear();changed.notify_all();
    }
}

void AsyncByteWriter::finish() {
    {std::lock_guard<std::mutex> lock(mutex);closing=true;changed.notify_all();}
    if (worker.joinable()) worker.join();
    if (failure) std::rethrow_exception(failure);
}
